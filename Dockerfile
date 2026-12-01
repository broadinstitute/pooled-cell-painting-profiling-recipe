FROM ghcr.io/prefix-dev/pixi:latest

WORKDIR /app

# Copy only the manifest and lock file so the dependency layer is cached
# until the environment changes.
COPY pixi.toml pixi.lock ./
RUN pixi install --locked

# Put the pixi environment on PATH so `python` resolves to it
ENV PATH="/app/.pixi/envs/default/bin:${PATH}"
