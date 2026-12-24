# packages
library(shiny)
library(bslib)          # bootstrap theme
library(shinyWidgets)   # pickerInput
library(shinyFeedback)  # input validation messages
library(shinyjs)        # reset the file input
library(DT)             # tables
library(plotly)         # interactive plot
library(RColorBrewer)   # effect modifier colors
library(future)         # run the bootstrap in a background process
library(promises)
library(ipc)            # progress bar and cancellation for the background process

plan(multisession)

# estimation functions (shared with case_study/case_study.R), helpers, and modules
source("R/estimators.R")
source("helper-functions.R")
source("mod-about.R")
source("mod-data.R")
source("mod-bootstrap.R")
source("mod-results.R")

options(shiny.maxRequestSize = 30 * 1024^2)      # allow uploads up to 30 MB
options(future.globals.maxSize = 1000 * 1024^2)  # data passed to the background process
