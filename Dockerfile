FROM python:3.13-slim-trixie
RUN apt-get update && apt-get install -y --no-install-recommends openfoam=1912.200626-3+b1 libopenfoam=1912.200626-3+b1 libgl1 libxrender1 libsm6 libxext6 && rm -rf /var/lib/apt/lists/*
ENV WM_PROJECT_DIR=/usr/share/openfoam WM_PROJECT_VERSION=v1912 PYTHONUNBUFFERED=1
WORKDIR /app
COPY requirements.txt ./
RUN pip install --no-cache-dir -r requirements.txt
COPY backend ./backend
COPY tests ./tests
COPY dist ./dist
COPY assets/geometry ./assets/geometry
RUN useradd --create-home --uid 10001 flowlab && mkdir /app/runs && chown flowlab:flowlab /app/runs
USER flowlab
EXPOSE 8080
CMD ["python", "-m", "uvicorn", "backend.server:app", "--host", "0.0.0.0", "--port", "8080"]
