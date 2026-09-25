#!/usr/bin/env bash
# =============================================================================
# setup_R.sh — install R + the MindLock R package stack on Ubuntu 24.04 (noble)
#
# Installs R 4.6.1 from the official CRAN apt repo, then adds the r2u repo so
# every CRAN package arrives as a prebuilt .deb (minutes, not ~45 min of
# compiling tidyverse/lme4/sjPlot from source).
#
# Run once, with sudo:   sudo bash code/setup_R.sh
# Idempotent — safe to re-run.
# =============================================================================

set -euo pipefail

if [[ $EUID -ne 0 ]]; then
  echo "ERROR: run with sudo — sudo bash code/setup_R.sh" >&2
  exit 1
fi

CODENAME="$(. /etc/os-release && echo "$VERSION_CODENAME")"
if [[ "$CODENAME" != "noble" ]]; then
  echo "WARNING: this script targets Ubuntu 24.04 (noble); found '$CODENAME'." >&2
  echo "         The r2u repo line below must match your release." >&2
fi

echo "==> [1/6] Base prerequisites"
apt-get update -qq
apt-get install -y --no-install-recommends \
  ca-certificates gnupg wget locales

# CRAN packages assume a UTF-8 locale; without it some string ops misbehave.
if ! locale -a 2>/dev/null | grep -qiE '^en_US\.utf-?8$'; then
  sed -i 's/^# *en_US.UTF-8/en_US.UTF-8/' /etc/locale.gen
  locale-gen en_US.UTF-8
fi

echo "==> [2/6] CRAN apt repo (R 4.6.x)"
wget -qO /etc/apt/trusted.gpg.d/cran_ubuntu_key.asc \
  https://cloud.r-project.org/bin/linux/ubuntu/marutter_pubkey.asc
echo "deb [arch=amd64] https://cloud.r-project.org/bin/linux/ubuntu ${CODENAME}-cran40/" \
  > /etc/apt/sources.list.d/cran.list

echo "==> [3/6] r2u binary repo (all of CRAN as .deb)"
wget -qO /etc/apt/trusted.gpg.d/cranapt_key.asc \
  https://eddelbuettel.github.io/r2u/assets/dirk_eddelbuettel_key.asc
echo "deb [arch=amd64] https://r2u.stat.illinois.edu/ubuntu ${CODENAME} main" \
  > /etc/apt/sources.list.d/cranapt.list

# Make r2u win over Ubuntu's own (older, R 4.3-era) r-cran-* packages.
cat > /etc/apt/preferences.d/99cranapt <<'EOF'
Package: *
Pin: release o=CRAN-Apt Project
Pin: release l=CRAN-Apt Packages
Pin-Priority: 700
EOF

apt-get update -qq

echo "==> [4/6] R itself"
apt-get install -y --no-install-recommends r-base-core r-base-dev

echo "==> [5/6] MindLock R packages (binaries via r2u)"
# Needed by repo/Rcode/C1-C4 and plot_sina_bar.R:
#   C1  rprime, tidyverse, wrapr
#   C2  ggplot2 ggforce ggpubr ggdist ggsignif emmeans data.table tidyverse
#       lme4 lmerTest sjPlot modelsummary
#   C3  data.table, tidyverse
#   plot_sina_bar.R  rlang, lmerTest, dplyr
# Plus RNifti: NIfTI I/O in R, the direct stand-in for python nibabel.
# Plus psych + readxl: code/profile_score.R ports the pre-registered composite risk
#   score from the shared drive's ScaleAnalysis.R, which uses psych::scoreItems and
#   psych::pca over item-level questionnaires read from .xlsx.
PKGS=(
  r-cran-rprime r-cran-tidyverse r-cran-wrapr r-cran-rlang
  r-cran-ggplot2 r-cran-ggforce r-cran-ggpubr r-cran-ggdist r-cran-ggsignif
  r-cran-emmeans r-cran-data.table
  r-cran-lme4 r-cran-lmertest
  r-cran-sjplot r-cran-modelsummary
  r-cran-rnifti
  r-cran-psych r-cran-readxl
)
apt-get install -y --no-install-recommends "${PKGS[@]}"

echo "==> [6/6] Default CRAN mirror for install.packages()"
# The C1/C2/C3 scripts call install.packages(new_packages) with no repos set,
# which errors/hangs under non-interactive Rscript. Setting a site-wide default
# makes that call work instead of stalling.
RPROFILE="$(R RHOME)/etc/Rprofile.site"
if ! grep -q 'MindLock default repos' "$RPROFILE" 2>/dev/null; then
  cat >> "$RPROFILE" <<'EOF'

## MindLock default repos — so install.packages() works non-interactively
local({
  r <- getOption("repos")
  r["CRAN"] <- "https://cloud.r-project.org"
  options(repos = r)
})
EOF
fi

echo
echo "==> Verifying"
Rscript -e 'cat("R:", R.version.string, "\n")' \
        -e 'p <- c("rprime","tidyverse","wrapr","ggplot2","ggforce","ggpubr",
                   "ggdist","ggsignif","emmeans","data.table","lme4","lmerTest",
                   "sjPlot","modelsummary","RNifti")' \
        -e 'ok <- vapply(p, requireNamespace, logical(1), quietly = TRUE)' \
        -e 'for (n in p) cat(sprintf("  %-14s %s\n", n, if (ok[[n]]) "OK" else "MISSING"))' \
        -e 'if (any(!ok)) { cat("\nMissing:", paste(p[!ok], collapse=", "), "\n"); quit(status = 1) }' \
        -e 'cat("\nAll packages present.\n")'

echo
echo "Done. R $(Rscript -e 'cat(as.character(getRversion()))') is on PATH as R / Rscript."
