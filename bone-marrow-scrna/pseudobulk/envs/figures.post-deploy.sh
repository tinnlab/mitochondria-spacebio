#!/usr/bin/env bash
# journalfig is distributed from GitHub, not conda-forge. Pinned to a commit (0.4.1)
# so a figure cannot change because the package moved underneath it.
set -euo pipefail
Rscript -e 'remotes::install_github("schisler-lab/journalfig@a7c449a18ab6d83fa25d09800467fa292e69e2b8", dependencies = FALSE, upgrade = "never")'
