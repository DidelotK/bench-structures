"""Verifie que le GPU Blackwell (sm_120) execute reellement des kernels PyTorch.

Ne se contente PAS de torch.cuda.is_available() : beaucoup de builds PyTorch
repondent True puis echouent avec "no kernel image is available for execution
on the device" au premier kernel lance, parce que la roue n'a pas ete compilee
pour sm_120. Ce script force donc l'execution de vrais kernels et compare le
resultat au CPU.

Sortie : exit code 0 si tout passe, 1 sinon. Ecrit results/gpu_check.json.
"""
import json
import platform
import subprocess
import sys
import time
from pathlib import Path

import torch

RESULTS = Path(__file__).resolve().parent.parent / "results"
RESULTS.mkdir(exist_ok=True)

report = {"ok": False, "checks": {}, "errors": []}


def check(name, fn):
    try:
        value = fn()
        report["checks"][name] = {"pass": True, "value": value}
        print(f"  [OK]   {name}: {value}")
        return True
    except Exception as exc:  # noqa: BLE001 - on veut tout rapporter
        report["checks"][name] = {"pass": False, "error": f"{type(exc).__name__}: {exc}"}
        report["errors"].append(f"{name}: {type(exc).__name__}: {exc}")
        print(f"  [FAIL] {name}: {type(exc).__name__}: {exc}")
        return False


print("=== Environnement ===")
check("python", lambda: platform.python_version())
check("platform", lambda: f"{platform.system()} {platform.release()}")
check("torch_version", lambda: torch.__version__)
check("torch_cuda_build", lambda: torch.version.cuda)

try:
    smi = subprocess.run(
        ["nvidia-smi", "--query-gpu=name,driver_version,memory.total",
         "--format=csv,noheader"],
        capture_output=True, text=True, timeout=30, check=False,
    )
    check("nvidia_smi", lambda: smi.stdout.strip())
except Exception as exc:  # noqa: BLE001
    report["errors"].append(f"nvidia_smi: {exc}")

print("\n=== Visibilite CUDA ===")
ok = check("cuda_is_available", lambda: torch.cuda.is_available())
if not ok or not torch.cuda.is_available():
    report["errors"].append("CUDA indisponible : arret.")
    (RESULTS / "gpu_check.json").write_text(json.dumps(report, indent=2))
    print("\nECHEC : CUDA indisponible.")
    sys.exit(1)

check("device_name", lambda: torch.cuda.get_device_name(0))
cap = torch.cuda.get_device_capability(0)
check("compute_capability", lambda: f"sm_{cap[0]}{cap[1]}")
arch_list = torch.cuda.get_arch_list()
check("torch_arch_list", lambda: arch_list)

# Le point critique : la capability du GPU doit figurer dans les arch compilees.
def arch_supported():
    want = f"sm_{cap[0]}{cap[1]}"
    if want not in arch_list:
        raise RuntimeError(
            f"{want} absent de la liste compilee {arch_list} : les kernels "
            f"seront introuvables (no kernel image available). Installer un "
            f"build CUDA 12.8+ : pip install torch --index-url "
            f"https://download.pytorch.org/whl/cu128"
        )
    return f"{want} present dans le build"

check("arch_compiled_for_this_gpu", arch_supported)
check("vram_total_GiB", lambda: round(torch.cuda.get_device_properties(0).total_memory / 1024**3, 1))

print("\n=== Execution reelle de kernels ===")

def real_matmul():
    """Un vrai kernel GEMM, dont on verifie le resultat contre le CPU."""
    torch.manual_seed(0)
    a_cpu = torch.randn(512, 512, dtype=torch.float32)
    b_cpu = torch.randn(512, 512, dtype=torch.float32)
    ref = a_cpu @ b_cpu
    got = (a_cpu.cuda() @ b_cpu.cuda()).cpu()
    torch.cuda.synchronize()
    err = (ref - got).abs().max().item()
    if err > 1e-3:
        raise RuntimeError(f"resultat GPU != CPU (erreur max {err})")
    return f"GEMM fp32 512x512 correct (erreur max {err:.2e})"

check("kernel_matmul_fp32", real_matmul)

def real_half():
    """fp16 : utilise par les modeles proteiques, chemin kernel different."""
    x = torch.randn(256, 256, device="cuda", dtype=torch.float16)
    y = (x @ x).float().sum().item()
    torch.cuda.synchronize()
    if y != y:  # NaN
        raise RuntimeError("NaN en fp16")
    return "GEMM fp16 execute"

check("kernel_matmul_fp16", real_half)

def real_bf16():
    x = torch.randn(256, 256, device="cuda", dtype=torch.bfloat16)
    y = (x @ x).float().sum().item()
    torch.cuda.synchronize()
    if y != y:
        raise RuntimeError("NaN en bf16")
    return "GEMM bf16 execute"

check("kernel_matmul_bf16", real_bf16)

def real_softmax_attention():
    """softmax + SDPA : le coeur d'un transformer proteique."""
    q = torch.randn(2, 8, 128, 64, device="cuda", dtype=torch.float16)
    out = torch.nn.functional.scaled_dot_product_attention(q, q, q)
    torch.cuda.synchronize()
    if torch.isnan(out).any():
        raise RuntimeError("NaN dans scaled_dot_product_attention")
    return f"SDPA fp16 OK, sortie {tuple(out.shape)}"

check("kernel_attention", real_softmax_attention)

def throughput():
    """Mesure un debit : un repli CPU silencieux serait ~100x plus lent."""
    a = torch.randn(4096, 4096, device="cuda", dtype=torch.float16)
    for _ in range(3):
        a @ a
    torch.cuda.synchronize()
    t0 = time.perf_counter()
    iters = 20
    for _ in range(iters):
        a @ a
    torch.cuda.synchronize()
    dt = time.perf_counter() - t0
    tflops = (2 * 4096**3 * iters) / dt / 1e12
    if tflops < 5:
        raise RuntimeError(
            f"{tflops:.1f} TFLOPS : trop lent pour une RTX 5090, repli CPU probable"
        )
    return f"{tflops:.1f} TFLOPS fp16 (GEMM 4096)"

check("gpu_throughput", throughput)

def memory_alloc():
    """Alloue 8 GiB pour confirmer que la VRAM est bien utilisable."""
    big = torch.empty(int(8 * 1024**3 // 2), device="cuda", dtype=torch.float16)
    used = torch.cuda.memory_allocated() / 1024**3
    del big
    torch.cuda.empty_cache()
    return f"{used:.1f} GiB alloues puis liberes"

check("vram_allocation", memory_alloc)

report["ok"] = all(c["pass"] for c in report["checks"].values())
(RESULTS / "gpu_check.json").write_text(json.dumps(report, indent=2))

print()
if report["ok"]:
    print("=== RESULTAT : GPU pleinement fonctionnel (kernels sm_120 executes) ===")
    sys.exit(0)
print("=== RESULTAT : ECHEC ===")
for e in report["errors"]:
    print(f"  - {e}")
sys.exit(1)
