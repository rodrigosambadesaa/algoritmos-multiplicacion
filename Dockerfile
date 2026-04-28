FROM python:3.12-slim

RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
    make \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /workspace

COPY requirements.txt ./
RUN pip install --no-cache-dir -r requirements.txt

COPY . .

RUN gcc -O3 -std=c11 -Wall -Wextra -Wpedantic src/benchmark.c third_party/bigint/bigint.c -o build/benchmark -lm

CMD ["bash", "-lc", "./build/benchmark && python scripts/generate_report.py && echo 'Proyecto ejecutado. Revisa data/results.csv y reports/informe.md' && ls -lah data reports"]
