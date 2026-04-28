# Practica dockerizada: algoritmos de multiplicacion BigInt en C

Esta practica compara empiricamente varios algoritmos de multiplicacion de enteros grandes para tamanos crecientes:

- 50 digitos
- 500 digitos
- 5000 digitos
- 50000 digitos
- 500000 digitos
- 5000000 digitos

Incluye:

- Implementacion en C de:
  - Multiplicacion tradicional (long multiplication)
  - Karatsuba
  - Toom-Cook 3
  - FFT tipo Schonhage-Strassen (aproximacion practica)
- Integracion de la libreria https://github.com/983/bigint para comparativa adicional
- Dockerfile y docker-compose
- Generacion de graficas e informe Markdown en Python
- Captura de especificaciones de maquina

## Estructura

- src/benchmark.c: benchmark principal en C
- third_party/bigint: libreria externa 983/bigint
- scripts/generate_report.py: genera graficas e informe
- data/results.csv: resultados numericos (generado)
- reports/informe.md: informe final (generado)
- reports/machine_specs.md: especificaciones de maquina (generado)

## Requisitos locales

- GCC
- Make
- Python 3.10+

Instalar dependencias Python:

```bash
pip install -r requirements.txt
```

## Ejecucion local

1) Compilar y ejecutar benchmark:

```bash
make benchmark
```

En Windows sin make puedes usar:

```bash
gcc -O3 -std=c11 -Wall -Wextra -Wpedantic src/benchmark.c third_party/bigint/bigint.c -o build/benchmark -lm
./build/benchmark
```

2) Generar informe y graficas:

```bash
python scripts/generate_report.py
```

Modo rapido de validacion (solo 50, 500 y 5000 digitos):

```bash
BENCH_QUICK=1 ./build/benchmark
```

Archivos de salida esperados:

- data/results.csv
- reports/benchmark_loglog.png
- reports/benchmark_linear.png
- reports/machine_specs.md
- reports/informe.md

## Ejecucion con Docker

Build y ejecucion con Docker:

```bash
docker build -t bigint-benchmark .
docker run --rm -v ${PWD}:/workspace bigint-benchmark
```

Con docker compose:

```bash
docker compose up --build
```

Para lanzar benchmark rapido dentro de Docker:

```bash
docker run --rm -e BENCH_QUICK=1 -v ${PWD}:/workspace bigint-benchmark bash -lc "./build/benchmark && python scripts/generate_report.py"
```

## Notas metodologicas

- Para evitar tiempos prohibitivos, algunos algoritmos se marcan como skipped en tamanos muy altos.
- La implementacion FFT es una aproximacion practica inspirada en la familia de metodos rapidos, no una implementacion formal exacta de Schonhage-Strassen modular.
- El informe calcula un ajuste empirico de complejidad usando modelo log-log: t = k * n^alpha.
