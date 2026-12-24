#!/bin/sh
# Launch the Shiny app from the repository root (R and the packages listed in README.md must be installed)
cd "$(dirname "$0")" || exit 1
Rscript -e "shiny::runApp('.', launch.browser = TRUE)"
