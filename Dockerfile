# The ARCADE model, Java and Python, ready to run the simulations, analysis and figures.

FROM eclipse-temurin:21-jdk AS arcade
# The merged version of the code used for the paper (a06080dd).
ARG ARCADE_COMMIT=8035a1f2c04520cc0e949f112a1d85bc8d1af7ab
RUN apt-get update && apt-get install -y --no-install-recommends git && rm -rf /var/lib/apt/lists/*
WORKDIR /arcade
RUN git clone -q https://github.com/bagherilab/ARCADE.git . \
    && git checkout -q "$ARCADE_COMMIT" \
    && ./gradlew -q jar \
    && cp "$(find . -name 'arcade-*.jar' | head -n 1)" /arcade.jar

FROM ghcr.io/astral-sh/uv:python3.14-trixie-slim
RUN apt-get update && apt-get install -y --no-install-recommends fonts-liberation && rm -rf /var/lib/apt/lists/*
COPY --from=eclipse-temurin:21-jre /opt/java/openjdk /opt/java/openjdk
COPY --from=arcade /arcade.jar /opt/arcade.jar
ENV ARCADE_JAR=/opt/arcade.jar \
    JAVA_BIN=/opt/java/openjdk/bin/java \
    MPLCONFIGDIR=/tmp/matplotlib \
    PYTHONDONTWRITEBYTECODE=1 \
    PATH=/work/.venv/bin:$PATH
WORKDIR /work
COPY pyproject.toml uv.lock README.md LICENSE ./
COPY analysis analysis
RUN uv sync --frozen --no-cache
COPY . .
CMD ["bash"]
