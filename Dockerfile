FROM python:3.11-slim

RUN apt-get update && apt-get install -y --no-install-recommends g++ \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app
COPY *.cpp /app/

RUN g++ -O3 -std=c++17 *.cpp -o /usr/local/bin/simulacion

CMD ["sh", "-c", "simulacion && python3 generar_panel.py"]
