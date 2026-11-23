# syntax=docker/dockerfile:1
# ==========================================================================
# Quantify_scar_pattern: research compendium image
#
# The computational environment of "Counting what counts: Measuring
# centripetality and controlling for scar count in core scar pattern
# analysis" (Xiao, Li and Marwick): R 4.6.1, the R package versions recorded
# in renv.lock (spharmlithic 0.2.0 and WdStar from GitHub among them), Quarto
# 1.9.38, and Liberation Sans, which has the same character widths as the
# Arial the figures are set in. The project is in
# /home/rstudio/Quantify_scar_pattern.
#
# Run it with RStudio Server in the browser:
#
#   docker run --rm -it -e PASSWORD=choose_one -p 8787:8787 \
#     ghcr.io/peiyuanxiao/quantify_scar_pattern:latest
#
# then open http://localhost:8787 (user rstudio, the password chosen above),
# open Quantify_scar_pattern/Quantify_scar_pattern.Rproj and run
# targets::tar_outdated(). In the published image it returns nothing: the
# pipeline has already been run, and results/, figures/ and
# paper/manuscript.docx are the outputs of that run.
#
# Or without RStudio:
#
#   docker run --rm -w /home/rstudio/Quantify_scar_pattern \
#     ghcr.io/peiyuanxiao/quantify_scar_pattern:latest \
#     Rscript -e "targets::tar_outdated()"
#
# Build arguments:
#
#   RUN_PIPELINE  false (default): the image contains the environment and
#                 the committed files of the compendium only. CI builds it this way
#                 when no published image can be pulled.
#                 true: the build also runs targets::tar_make() in the project,
#                 so the image contains the targets store (_targets/) and every
#                 output of the pipeline, and the build fails unless
#                 targets::tar_outdated() is empty afterwards. The published
#                 image is built this way. The log of that run is kept in
#                 /home/rstudio/tar_make_build.log.
#
#   docker build --build-arg RUN_PIPELINE=true --build-arg QSP_MAX_CORES=8 \
#     -t quantify_scar_pattern .
#
# The environment variable QSP_MAX_CORES (unset here) caps the number of
# parallel workers of the pipeline, e.g. docker run -e QSP_MAX_CORES=2 ...
# Given as a build argument (--build-arg QSP_MAX_CORES=8), it caps the run
# of RUN_PIPELINE=true in the same way. It does not change any result: every
# parallel task sets its own seed. Use it when Docker has less than about
# 8 GB of memory: by default, the unit sh_false_pos starts up to 14 worker
# processes, which ran out of memory in a 7.7 GB Docker VM, while 8 workers
# peaked at about 7.3 GB.
#
# The packages from GitHub are downloaded through the GitHub API, which
# allows 60 anonymous requests an hour. CI passes its token as a build
# secret (--secret id=GITHUB_PAT,env=GITHUB_PAT), which is not stored in
# the image; a local build needs none.
# ==========================================================================
FROM rocker/verse:4.6.1

LABEL org.opencontainers.image.source="https://github.com/PeiyuanXiao/Quantify_scar_pattern" \
      org.opencontainers.image.url="https://github.com/PeiyuanXiao/Quantify_scar_pattern" \
      org.opencontainers.image.title="Quantify_scar_pattern research compendium" \
      org.opencontainers.image.description="R 4.6.1, the packages of renv.lock, Quarto 1.9.38 and the targets pipeline of 'Counting what counts: Measuring centripetality and controlling for scar count in core scar pattern analysis'" \
      org.opencontainers.image.authors="Pei-Yuan Xiao, Hao Li, Ben Marwick" \
      org.opencontainers.image.licenses="MIT AND CC-BY-4.0"

ENV PROJ_DIR=/home/rstudio/Quantify_scar_pattern

# ---- fonts ---------------------------------------------------------------
# The figures are set in Arial, which Linux lacks. Liberation Sans has the
# same metrics, so the text-width checks of the figure scripts give the same
# answers; fontconfig substitutes it for Arial once it is installed. Without
# it, Arial resolves to Nimbus Sans in this base image.
RUN apt-get update \
 && apt-get install -y --no-install-recommends fonts-liberation \
 && rm -rf /var/lib/apt/lists/* \
 && fc-cache -f \
 && echo "fc-match Arial: $(fc-match Arial)" \
 && fc-match Arial | grep -q '"Liberation Sans"'

# ---- Quarto --------------------------------------------------------------
# rocker/verse links /usr/local/bin/quarto to the Quarto bundled with
# RStudio Server (1.10.18 in this base image). The manuscript was rendered
# with Quarto 1.9.38, so that version is installed and linked instead.
# QUARTO_PATH is the variable the quarto R package, and through it
# tarchetypes::tar_quarto(), reads first.
ARG QUARTO_VERSION=1.9.38
ENV QUARTO_PATH=/opt/quarto-${QUARTO_VERSION}/bin/quarto
RUN mkdir -p /opt/quarto-${QUARTO_VERSION} \
 && curl -fsSL "https://github.com/quarto-dev/quarto-cli/releases/download/v${QUARTO_VERSION}/quarto-${QUARTO_VERSION}-linux-amd64.tar.gz" \
    | tar -xz -C /opt/quarto-${QUARTO_VERSION} --strip-components=1 \
 && ln -sf ${QUARTO_PATH} /usr/local/bin/quarto \
 && echo "quarto --version: $(quarto --version)" \
 && test "$(quarto --version)" = "${QUARTO_VERSION}"

# ---- R packages ----------------------------------------------------------
# renv is not activated in this project (there is no .Rprofile), so the
# packages are installed straight into the site library of the image, where
# every user and every working directory finds them. renv.lock is copied on
# its own first, so that editing the analysis does not repeat the restore.
#
# Binaries come from a dated snapshot of Posit Package Manager that has every
# locked CRAN version, 112 of the 121 as its current ones and the other nine
# in its archive. Either way renv installs the version in renv.lock, and the
# check below fails the build if any package differs.
#
# The renv cache is switched off for the restore: with it, renv would
# install into root's cache and leave only links in the site library, which
# no other user could follow. The sandbox, which shields the system library
# of an activated project, is switched off for the same reason.
ARG PPM_SNAPSHOT=2026-09-15
ARG RENV_VERSION=1.2.4
COPY renv.lock /tmp/renv-restore/renv.lock
WORKDIR /tmp/renv-restore
RUN --mount=type=secret,id=GITHUB_PAT,required=false \
    if [ -s /run/secrets/GITHUB_PAT ]; then export GITHUB_PAT="$(cat /run/secrets/GITHUB_PAT)"; fi \
 && export RENV_CONFIG_CACHE_ENABLED=FALSE RENV_CONFIG_SANDBOX_ENABLED=FALSE \
 && R --no-save --quiet <<'EOF'
repo <- c(CRAN = paste0("https://packagemanager.posit.co/cran/__linux__/noble/",
                        Sys.getenv("PPM_SNAPSHOT")))
lib  <- .libPaths()[1]                       # /usr/local/lib/R/site-library
want <- Sys.getenv("RENV_VERSION")
install.packages("renv", lib = lib, repos = repo)
if (as.character(packageVersion("renv", lib.loc = lib)) != want)
  install.packages(sprintf("https://cran.r-project.org/src/contrib/Archive/renv/renv_%s.tar.gz", want),
                   lib = lib, repos = NULL, type = "source")
stopifnot(as.character(packageVersion("renv", lib.loc = lib)) == want)
renv::restore(lockfile = "renv.lock", library = lib, repos = repo, prompt = FALSE)
EOF

# Every package of renv.lock, as R finds it on the default library path,
# must have the locked version (and, for GitHub packages, the locked commit).
RUN R --no-save --quiet <<'EOF'
lock <- jsonlite::fromJSON("/tmp/renv-restore/renv.lock", simplifyVector = FALSE)
stopifnot(identical(as.character(getRversion()), lock$R$Version))
bad <- character()
for (p in names(lock$Packages)) {
  rec <- lock$Packages[[p]]
  d <- suppressWarnings(packageDescription(p))
  got <- if (is.list(d)) d$Version else "not installed"
  if (!identical(got, rec$Version)) bad <- c(bad, sprintf("%s: %s, locked %s", p, got, rec$Version))
  if (identical(rec$Source, "GitHub") && is.list(d) && !identical(d$RemoteSha, rec$RemoteSha))
    bad <- c(bad, sprintf("%s: commit %s, locked %s", p, d$RemoteSha, rec$RemoteSha))
}
if (length(bad)) stop("installed packages differ from renv.lock:\n", paste(bad, collapse = "\n"))
cat(sprintf("all %d packages of renv.lock installed at the locked versions\n", length(lock$Packages)))
for (p in c("spharmlithic", "WdStar")) {
  d <- packageDescription(p)
  cat(sprintf("%s %s, %s/%s@%s, in %s\n", p, d$Version, d$RemoteUsername, d$RemoteRepo,
              substr(d$RemoteSha, 1, 7), dirname(system.file(package = p))))
}
EOF

# ---- the compendium ------------------------------------------------------
# Owned by rstudio, so that RStudio users can rerun the pipeline. --chown on
# the COPY rather than a separate chown -R, which would write every file into
# a second layer.
RUN mkdir -p ${PROJ_DIR} && chown rstudio:rstudio ${PROJ_DIR}
COPY --chown=rstudio:rstudio . ${PROJ_DIR}
WORKDIR ${PROJ_DIR}

# ---- the pipeline (optional, see RUN_PIPELINE above) ----------------------
# Run as rstudio, so that the store and the outputs it writes belong to the
# user who opens the project in RStudio. runuser instead of a USER line: the
# image must end as root (see the foot of this file).
#
# The file times are first rounded down to whole seconds. tar_source() keeps
# source references, so the lists of functions in R/ (GRADIENTS, M_MODELS)
# are hashed together with the modification time of their file. An image
# layer stores whole seconds only: times with a fraction of a second would
# change when the image is written, and twelve targets would then appear
# outdated in the finished image although nothing in them changed.
ARG RUN_PIPELINE=false
ARG QSP_MAX_CORES
RUN <<'EOF'
set -e
if [ "$RUN_PIPELINE" != "true" ]; then
  echo "RUN_PIPELINE=$RUN_PIPELINE: the pipeline is not run"
  exit 0
fi
as_rstudio() { runuser -u rstudio -- env HOME=/home/rstudio USER=rstudio "$@"; }
find "$PROJ_DIR" -type f -exec sh -c 'for f; do touch -m -d "@$(stat -c %Y "$f")" "$f"; done' sh {} +
log=/home/rstudio/tar_make_build.log
echo "QSP_MAX_CORES=${QSP_MAX_CORES:-unset}; cores seen by R: $(Rscript -e 'cat(parallel::detectCores())')"
start=$(date +%s)
if ! as_rstudio R --no-save --quiet -e "targets::tar_make()" > "$log" 2>&1; then
  tail -n 300 "$log"
  echo "targets::tar_make() failed"
  exit 1
fi
end=$(date +%s)
chown rstudio:rstudio "$log"
tail -n 40 "$log"
echo "targets::tar_make() took $(( (end - start) / 60 )) min $(( (end - start) % 60 )) s"
as_rstudio R --no-save --quiet -e 'o <- targets::tar_outdated(); if (length(o)) stop("outdated after tar_make(): ", paste(o, collapse = ", ")); cat("targets::tar_outdated(): none\n")'
EOF

# No USER instruction: rocker's entrypoint (/init, s6-overlay) has to start as
# root to bring up RStudio Server before it drops to the rstudio user.
