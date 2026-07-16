# KatalistSeek backend image.  BUILD FROM THE REPO ROOT so the katalistseek package + the prebuilt
# Rhea index are in the context:
#     docker build -f webapp/backend/Dockerfile -t katalistseek-api .
#
# Cloud Run:  gcloud run deploy ... --source . (Cloud Build reads this Dockerfile; see the plan T7).
FROM python:3.13-slim

# System deps:
#  - fpocket  : pocket geometry (the core shells out to it).  Debian package, no build needed.
#  RDKit is a pip wheel (manylinux), NOT apt.  BLAST is a REMOTE EBI REST service in this codebase
#  (katalistseek/clients/blast.py -> https://www.ebi.ac.uk/Tools/services/rest/ncbiblast), so there
#  is NO local blastp/makeblastdb to install.  Clustal Omega is likewise a remote EBI job.
RUN apt-get update && apt-get install -y --no-install-recommends \
      fpocket \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app

# Install the core package + backend deps.  Copy the whole (ignore-filtered) context so `pip install
# -e .` sees pyproject.toml and the katalistseek/ package, and the bundled Rhea index lands at
# /app/data/rhea_chebi_index.json (where clients/rhea_index.py:INDEX_PATH expects it).
COPY . /app
RUN pip install --no-cache-dir -e . \
    && pip install --no-cache-dir -r webapp/backend/requirements.txt

ENV PYTHONUNBUFFERED=1
# Cloud Run injects $PORT (usually 8080); default it for plain `docker run`.
ENV PORT=8080
# Run from the backend dir so `app.main:app` resolves; katalistseek is importable (pip-installed).
WORKDIR /app/webapp/backend
CMD exec uvicorn app.main:app --host 0.0.0.0 --port ${PORT}
