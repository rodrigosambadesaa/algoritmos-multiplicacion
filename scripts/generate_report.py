import math
import os
import platform
from datetime import datetime

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import psutil

RESULTS_PATH = "data/results.csv"
REPORTS_DIR = "reports"


def ensure_dirs() -> None:
    os.makedirs(REPORTS_DIR, exist_ok=True)


def collect_machine_specs() -> dict:
    vm = psutil.virtual_memory()
    cpu_freq = psutil.cpu_freq()
    specs = {
        "timestamp": datetime.now().isoformat(),
        "system": platform.system(),
        "release": platform.release(),
        "version": platform.version(),
        "machine": platform.machine(),
        "processor": platform.processor() or "N/A",
        "python": platform.python_version(),
        "physical_cores": psutil.cpu_count(logical=False),
        "logical_cores": psutil.cpu_count(logical=True),
        "cpu_freq_mhz": round(cpu_freq.max, 2) if cpu_freq else None,
        "ram_gb": round(vm.total / (1024**3), 2),
    }
    return specs


def write_machine_specs_md(specs: dict) -> str:
    out_path = os.path.join(REPORTS_DIR, "machine_specs.md")
    lines = [
        "# Especificaciones de la maquina",
        "",
        f"- Fecha de captura: {specs['timestamp']}",
        f"- Sistema: {specs['system']} {specs['release']}",
        f"- Version SO: {specs['version']}",
        f"- Arquitectura: {specs['machine']}",
        f"- Procesador: {specs['processor']}",
        f"- Nucleos fisicos: {specs['physical_cores']}",
        f"- Nucleos logicos: {specs['logical_cores']}",
        f"- Frecuencia maxima CPU (MHz): {specs['cpu_freq_mhz']}",
        f"- RAM total (GB): {specs['ram_gb']}",
        f"- Python: {specs['python']}",
        "",
    ]
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))
    return out_path


def fit_complexity(df_algo: pd.DataFrame) -> dict:
    x = df_algo["size_digits"].to_numpy(dtype=float)
    y = df_algo["seconds"].to_numpy(dtype=float)

    mask = (x > 0) & (y > 0)
    x = x[mask]
    y = y[mask]

    if len(x) < 2:
        return {"alpha": float("nan"), "k": float("nan"), "r2": float("nan")}

    lx = np.log(x)
    ly = np.log(y)
    alpha, logk = np.polyfit(lx, ly, deg=1)
    pred = alpha * lx + logk

    ss_res = np.sum((ly - pred) ** 2)
    ss_tot = np.sum((ly - np.mean(ly)) ** 2)
    r2 = 1 - (ss_res / ss_tot if ss_tot != 0 else float("nan"))

    return {"alpha": float(alpha), "k": float(math.exp(logk)), "r2": float(r2)}


def plot_results(df: pd.DataFrame) -> None:
    valid = df[df["skipped"] == 0].copy()

    plt.figure(figsize=(11, 7))
    for algo, group in valid.groupby("algorithm"):
        group = group.sort_values("size_digits")
        plt.plot(group["size_digits"], group["seconds"], marker="o", linewidth=2, label=algo)
    plt.xscale("log")
    plt.yscale("log")
    plt.xlabel("Tamano de entrada (digitos)")
    plt.ylabel("Tiempo (s)")
    plt.title("Benchmark de multiplicacion de enteros grandes")
    plt.grid(True, which="both", linestyle="--", alpha=0.4)
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(REPORTS_DIR, "benchmark_loglog.png"), dpi=180)
    plt.close()

    plt.figure(figsize=(11, 7))
    for algo, group in valid.groupby("algorithm"):
        group = group.sort_values("size_digits")
        plt.plot(group["size_digits"], group["seconds"], marker="o", linewidth=2, label=algo)
    plt.xlabel("Tamano de entrada (digitos)")
    plt.ylabel("Tiempo (s)")
    plt.title("Benchmark de multiplicacion de enteros grandes (escala lineal)")
    plt.grid(True, linestyle="--", alpha=0.4)
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(REPORTS_DIR, "benchmark_linear.png"), dpi=180)
    plt.close()


def build_report(df: pd.DataFrame, specs_path: str) -> None:
    valid = df[df["skipped"] == 0].copy()

    complexity_rows = []
    for algo, group in valid.groupby("algorithm"):
        fit = fit_complexity(group)
        complexity_rows.append(
            {
                "algorithm": algo,
                "alpha": fit["alpha"],
                "k": fit["k"],
                "r2": fit["r2"],
            }
        )

    cdf = pd.DataFrame(complexity_rows).sort_values("alpha")

    best_per_size = []
    for size, group in valid.groupby("size_digits"):
        row = group.loc[group["seconds"].idxmin()]
        best_per_size.append((int(size), row["algorithm"], float(row["seconds"])))

    lines = []
    lines.append("# Informe de practica: multiplicacion de BigInt")
    lines.append("")
    lines.append("## Objetivo")
    lines.append(
        "Comparar empiricamente algoritmos de multiplicacion de enteros grandes sobre entradas de longitud creciente "
        "(50, 500, 5000, 50000, 500000 y 5000000 digitos) en una practica dockerizada en C."
    )
    lines.append("")
    lines.append("## Algoritmos evaluados")
    lines.append("- traditional_long_multiplication: algoritmo escolar O(n^2).")
    lines.append("- karatsuba: divide y venceras con complejidad teorica O(n^log2(3)) ~= O(n^1.585).")
    lines.append("- toom_cook_3: extension 3-way de Karatsuba, teoricamente O(n^log3(5)) ~= O(n^1.465).")
    lines.append(
        "- schonhage_strassen_like_fft: convolucion FFT compleja, representativa de ideas tipo Schonhage-Strassen "
        "(asintoticamente cercana a O(n log n) en implementaciones teoricas sobre anillos adecuados)."
    )
    lines.append("- bigint_983_builtin_mul: multiplicacion interna de la libreria 983/bigint (incluye Karatsuba con umbral interno).")
    lines.append("")
    lines.append("## Nota tecnica")
    lines.append(
        "La implementacion llamada schonhage_strassen_like_fft usa FFT compleja en punto flotante como aproximacion practica. "
        "No es una implementacion estricta de Schonhage-Strassen con transformadas modulares."
    )
    lines.append("")
    lines.append("## Datos brutos")
    lines.append("")
    lines.append(df.to_markdown(index=False))
    lines.append("")
    lines.append("## Ajuste empirico de complejidad (modelo t = k * n^alpha)")
    lines.append("")
    if not cdf.empty:
        lines.append(cdf.to_markdown(index=False, floatfmt=".4f"))
    else:
        lines.append("No hay suficientes datos para ajuste.")
    lines.append("")
    lines.append("## Algoritmo mas rapido por tamano")
    for size, algo, sec in best_per_size:
        lines.append(f"- {size} digitos: {algo} ({sec:.6f} s)")
    lines.append("")
    lines.append("## Conclusiones")
    lines.append(
        "1. El algoritmo tradicional escala mal y deja de ser competitivo rapidamente, confirmando el comportamiento cuadratico."
    )
    lines.append(
        "2. Karatsuba mejora de forma clara para tamanos medios, reduciendo el crecimiento temporal frente al metodo escolar."
    )
    lines.append(
        "3. Toom-Cook 3 presenta potencial asintotico superior, pero su coste constante puede penalizar tamanos pequenos y medianos."
    )
    lines.append(
        "4. En grandes entradas, metodos tipo FFT dominan por su crecimiento subcuadratico, incluso considerando overhead de transformadas."
    )
    lines.append(
        "5. La libreria 983/bigint ofrece muy buen compromiso practico por su implementacion optimizada y politica de umbrales internas."
    )
    lines.append("")
    lines.append("## Artefactos generados")
    lines.append("- reports/benchmark_loglog.png")
    lines.append("- reports/benchmark_linear.png")
    lines.append("- data/results.csv")
    lines.append(f"- {specs_path}")
    lines.append("")

    with open(os.path.join(REPORTS_DIR, "informe.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines))


def main() -> None:
    ensure_dirs()

    if not os.path.exists(RESULTS_PATH):
        raise FileNotFoundError(
            "No existe data/results.csv. Ejecuta primero el benchmark en C (make benchmark)."
        )

    specs = collect_machine_specs()
    specs_path = write_machine_specs_md(specs)

    df = pd.read_csv(RESULTS_PATH)
    plot_results(df)
    build_report(df, specs_path)

    print("Informe generado en reports/informe.md")


if __name__ == "__main__":
    main()
