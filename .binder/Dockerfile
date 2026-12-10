# ==========================================================================
# Binder image: RStudio in the browser, nothing to install locally.
#
# Built on the published compendium image (the root Dockerfile, built with
# RUN_PIPELINE=true), which already contains R 4.6.1, the package versions of
# renv.lock, Quarto 1.9.38 and the full output of the pipeline. A session
# therefore opens on a finished project: targets::tar_outdated() is empty,
# and results/, figures/ and paper/manuscript.docx can be read at once, as
# can every table through targets::tar_read().
#
# The limits of mybinder.org are real and worth stating:
#   * about 2 GB of memory and one core (QSP_MAX_CORES=1 below, so that the
#     pipeline never starts more workers than that);
#   * nothing persists: files written in a session are lost when it closes
#     or after a few minutes without activity.
# A cold tar_make() takes about 20 minutes on one core; whether it fits in
# the memory of a Binder session has not been tested. Rerunning a single
# light target after an edit, with targets::tar_make(names = ...), does;
# for anything heavier, use the image itself (see the README).
#
# The project in the session is the copy inside the base image, from the
# commit that image was built from, which may be older than the commit
# Binder was launched on.
#
# Built from the compendium image rather than rocker/binder, which stops at
# an older R; the Binder layer below is what rocker/binder would have added.
# ==========================================================================
ARG BASE_IMAGE=ghcr.io/peiyuanxiao/quantify_scar_pattern:latest
FROM ${BASE_IMAGE}

# Set with ENV on purpose. BinderHub calls repo2docker with --user-name=jovyan
# --user-id=1000, and repo2docker passes them to the build as
# --build-arg NB_USER=jovyan --build-arg NB_UID=1000. An ARG would accept that
# override, and USER ${NB_USER} below would then stop the build with "unable
# to find user jovyan": rocker images have one uid-1000 account, and it is
# named rstudio. As ENV, the two build arguments go unused (Docker warns and
# continues), which is how rocker/binder is built; mybinder.org only requires
# the container to run as uid 1000. They must still be set, because the
# Binder machinery reads them.
ENV NB_USER=rstudio
ENV NB_UID=1000
ENV HOME=/home/rstudio
ENV QSP_MAX_CORES=1

USER root

# ---- the Binder layer ----------------------------------------------------
# jupyter-server-proxy with jupyter-rsession-proxy is what makes
# ?urlpath=rstudio open the RStudio session that Binder starts.
RUN apt-get update \
 && apt-get install -y --no-install-recommends python3-pip python3-venv \
 && rm -rf /var/lib/apt/lists/*

ENV VIRTUAL_ENV=/opt/venv
ENV PATH=${VIRTUAL_ENV}/bin:${PATH}
RUN python3 -m venv ${VIRTUAL_ENV} \
 && pip install --no-cache-dir \
      jupyterhub notebook jupyterlab jupyter-server-proxy jupyter-rsession-proxy \
 && chmod -R a+rX ${VIRTUAL_ENV}

# ---- a writable home -----------------------------------------------------
# The whole home directory must be writable by uid 1000, the project inside
# it included. Quarto writes to $HOME/.cache/quarto on every call, even the
# `quarto inspect` that tar_quarto() runs when _targets.R is merely read, and
# without a writable home it stops with "PermissionDenied". The project and
# its targets store already belong to rstudio in the base image; only what
# does not is changed here, so the store is not copied into a second layer.
RUN mkdir -p ${HOME}/.cache ${HOME}/.local \
 && find ${HOME} ! -user ${NB_UID} -exec chown ${NB_UID}:${NB_UID} {} + \
 && test -z "$(find ${HOME} ! -user ${NB_UID} -print -quit)"

# Binder runs the container as NB_USER; unlike the base image, there is no
# s6 entrypoint here that has to start as root.
USER ${NB_USER}
WORKDIR ${PROJ_DIR}
