# KatalistSeek backend image.  BUILD FROM THE REPO ROOT so the katalistseek package + the prebuilt
# Rhea index are in the context, and TARGET linux/amd64 (Cloud Run's runtime — also required so
# fpocket links its bundled LINUXAMD64 molfile plugin):
#     docker build --platform linux/amd64 -f webapp/backend/Dockerfile -t katalistseek-api .
#
# Cloud Run:  gcloud run deploy ... --source .  (Cloud Build builds amd64 by default; see plan T7).

# ---- stage 1: compile fpocket from source --------------------------------------------------------
# fpocket is NOT in Debian's repos, so we build it.  Two gotchas handled here:
#  - GCC 14 (trixie) promotes -Wincompatible-pointer-types to a hard error; fpocket 4.2.3's C
#    predates that, so we pass -fpermissive (GCC 14's escape hatch to demote it back to a warning).
#  - fpocket bundles a prebuilt LINUXAMD64 molfile plugin (.a), so the image MUST be amd64.
FROM python:3.13-slim AS fpocket-builder
RUN apt-get update && apt-get install -y --no-install-recommends \
      git build-essential libnetcdf-dev \
    && rm -rf /var/lib/apt/lists/*
RUN git clone --depth 1 --branch 4.2.3 https://github.com/Discngine/fpocket.git /tmp/fpocket \
    && cd /tmp/fpocket \
    && sed -i 's/-std=gnu99/-std=gnu99 -fpermissive/' makefile \
    && make && make install          # installs /usr/local/bin/fpocket (statically links molfile)

# ---- stage 2: runtime image ----------------------------------------------------------------------
FROM python:3.13-slim
# Runtime shared libs:
#  - libstdc++6           : fpocket + the RDKit/gemmi C++ wheels.
#  - libxrender1 libxext6 libexpat1 : RDKit's rdMolDraw2D (SVG depiction, app/depict.py) links these.
# BLAST and Clustal Omega are REMOTE EBI REST services in this codebase — no local binary needed.
RUN apt-get update && apt-get install -y --no-install-recommends \
      libstdc++6 libxrender1 libxext6 libexpat1 \
    && rm -rf /var/lib/apt/lists/*
COPY --from=fpocket-builder /usr/local/bin/fpocket /usr/local/bin/fpocket

WORKDIR /app
# Copy the (ignore-filtered) context so `pip install -e .` sees pyproject.toml + the katalistseek/
# package, and the bundled Rhea index lands at /app/data/rhea_chebi_index.json (where
# clients/rhea_index.py:INDEX_PATH expects it).
COPY . /app
RUN pip install --no-cache-dir -e . \
    && pip install --no-cache-dir -r webapp/backend/requirements.txt

# Seed the runtime HTTP cache with the demo molecules' PubChem responses. PubChem throttles Cloud
# Run's IP, so these pre-fetched (full-stereo) entries let the example + money-shot molecules resolve
# from cache, while arbitrary molecules fall through to the live CACTUS fallback. Entries are
# immutable structure lookups (name -> SMILES/CID), safe to bake.
RUN mkdir -p /app/data/http_cache && cp webapp/backend/warm_cache/*.json /app/data/http_cache/

ENV PYTHONUNBUFFERED=1
# Cloud Run injects $PORT (usually 8080); default it for plain `docker run`.
ENV PORT=8080
# Run from the backend dir so `app.main:app` resolves; katalistseek is importable (pip-installed).
WORKDIR /app/webapp/backend
CMD exec uvicorn app.main:app --host 0.0.0.0 --port ${PORT}
