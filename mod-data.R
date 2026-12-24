# data upload and variable selection module

data_ui <- function(id) {
  ns <- NS(id)
  tabPanel(
    title = "Upload Data",
    value = ns("tab"),
    useShinyFeedback(),
    useShinyjs(),
    div(
      style = "margin-bottom: 50px;",
      h2("Upload Data"),
      checkboxInput(ns("upload_sample"), "Load synthetic sample data"),
      fileInput(ns("upload"), NULL, buttonLabel = "Browse", accept = ".csv"),
      DTOutput(ns("raw_data")),
      uiOutput(ns("next_varselect_ui")),
      uiOutput(ns("varselect")),
      uiOutput(ns("next_varverify_ui")),
      uiOutput(ns("varverify")),
      DTOutput(ns("varverify_table")),
      uiOutput(ns("next_bootstrap_ui"))
    )
  )
}

data_server <- function(id, store) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns
    next_button <- function(id, label) actionButton(ns(id), paste(" Next:", label), icon("hand-pointer"), class = "btn-outline-primary")

    # changing the data or the variables clears everything downstream
    clear <- function() { store$analysis <- NULL; store$verification <- NULL }

    ##### data source: the sample data and an uploaded file replace one another
    observeEvent(input$upload_sample, {
      if (input$upload_sample) {
        clear()
        store$data <- read.csv("data/toy_data.csv", check.names = FALSE)
        shinyjs::reset("upload")
      } else if (identical(store$source, "sample")) {
        clear()
        store$data <- NULL
      }
      store$source <- if (input$upload_sample) "sample" else store$source
    }, ignoreInit = TRUE)

    observeEvent(input$upload, {
      data <- tryCatch({
        if (tolower(tools::file_ext(input$upload$name)) != "csv") stop("Please upload a .csv file.")
        d <- read.csv(input$upload$datapath, check.names = FALSE, na.strings = c("NA", ""))
        if (ncol(d) < 3 || !nrow(d)) stop("The file needs at least three columns and one row.")
        if (anyDuplicated(names(d)) || any(names(d) == "")) stop("Column names must be unique and not blank.")
        if (any(grepl("`|\\\\", names(d))) || any(c(".n", ".") %in% names(d))) stop("Column names cannot contain backticks or backslashes, or be '.' or '.n'.")
        d
      }, error = function(e) { showNotification(conditionMessage(e), type = "error"); NULL })
      if (is.null(data)) return()
      clear()
      store$source <- "upload"
      store$data <- data
      updateCheckboxInput(session, "upload_sample", value = FALSE)
    })

    output$raw_data <- renderDT({
      req(store$data)
      datatable(store$data, rownames = FALSE, options = list(scrollX = TRUE, scrollY = "200px"))
    })

    ##### variable selection
    output$next_varselect_ui <- renderUI({
      req(store$data)
      next_button("next_varselect", "Variable Selection")
    })

    output$varselect <- renderUI({
      req(store$data, input$next_varselect)
      vars <- names(store$data)
      pick <- function(id, label) pickerInput(ns(id), label, choices = vars, multiple = TRUE, options = list(`actions-box` = TRUE, `live-search` = TRUE))
      tagList(
        h3("Variable Selection"),
        fluidRow(
          column(4, selectInput(ns("y"), "Outcome:", c("", vars)), uiOutput(ns("y_level_ui"))),
          column(4, selectInput(ns("a"), "Exposure (binary):", c("", vars)), uiOutput(ns("a_level_ui")))
        ),
        fluidRow(
          column(4, pick("covariates", "Covariates (confounders):")),
          column(4, pick("ems", "Candidate effect modifiers (binary):"))
        ),
        p("Each effect modifier is always included in its own exposure model. If an effect modifier is also a confounder, select it as a
          covariate too, so that it is adjusted for in the ATE and when the other effect modifiers are analyzed.")
      )
    })

    # binary variables that are not coded 0/1 need a level to be coded 1
    level_ui <- function(id, label) renderUI({
      v <- req(input[[id]])
      x <- req(store$data)[[v]]
      if (!check_binary(x) || check_binary_numeric(x)) return()
      selectInput(ns(paste0(id, "_level")), label, sort(unique(as.character(na.omit(x)))))
    })
    output$y_level_ui <- level_ui("y", "Outcome level coded 1 (event):")
    output$a_level_ui <- level_ui("a", "Exposure level coded 1 (exposed):")

    # the outcome and exposure cannot also be covariates or effect modifiers
    observeEvent(list(input$y, input$a), {
      req(store$data)
      vars <- setdiff(names(store$data), c(input$y, input$a))
      for (id in c("covariates", "ems")) updatePickerInput(session, id, choices = vars, selected = intersect(input[[id]], vars))
    }, ignoreInit = TRUE)

    observeEvent(input$y, {
      hideFeedback("y")
      x <- store$data[[req(input$y)]]
      if (is.numeric(x) || check_binary(x)) showFeedbackSuccess("y", paste(input$y, "can be used as the outcome."))
      else showFeedbackDanger("y", "The outcome must be binary or numeric.")
    })
    observeEvent(input$a, {
      hideFeedback("a")
      x <- store$data[[req(input$a)]]
      if (check_binary(x)) showFeedbackSuccess("a", paste(input$a, "is a binary variable."))
      else showFeedbackDanger("a", "The exposure must be binary.")
    })

    observeEvent(list(input$y, input$a, input$covariates, input$ems, input$y_level, input$a_level), clear(), ignoreInit = TRUE, ignoreNULL = FALSE)

    output$next_varverify_ui <- renderUI({
      req(input$next_varselect, input$y, input$a, input$covariates, input$ems)
      next_button("next_varverify", "Variable Verification")
    })

    ##### build the analysis dataset from the selected variables only
    observeEvent(input$next_varverify, {
      problem <- function(text) { clear(); showNotification(text, type = "error", duration = 10) }
      d <- store$data
      y <- input$y; a <- input$a; covariates <- input$covariates; ems <- input$ems
      if (y == a) return(problem("The outcome and exposure must be different variables."))
      if (!check_binary(d[[a]])) return(problem("The exposure must be binary."))
      if (!is.numeric(d[[y]]) && !check_binary(d[[y]])) return(problem("The outcome must be binary or numeric."))
      bad <- ems[!vapply(d[ems], check_binary, logical(1))]
      if (length(bad)) return(problem(paste("Effect modifiers must be binary. Please remove or recode:", paste(bad, collapse = ", "))))

      d <- d[unique(c(y, a, covariates, ems))]
      n_all <- nrow(d)
      percent_na <- colMeans(is.na(d)) * 100
      types <- vapply(d, variable_type, character(1))
      d <- d[stats::complete.cases(d), , drop = FALSE]
      constant <- names(d)[vapply(d, function(x) length(unique(x)) < 2, logical(1))]
      if (length(constant)) return(problem(paste("No variation among complete rows in:", paste(constant, collapse = ", "))))

      # code binary variables 0/1
      coded <- setNames(rep("", length(d)), names(d))
      labels <- setNames(ems, ems)
      for (v in unique(c(y, a, ems))) if (check_binary(d[[v]]) && !check_binary_numeric(d[[v]])) {
        level <- if (v == y) input$y_level else if (v == a) input$a_level else default_level(d[[v]])
        d[[v]] <- recode_binary(d[[v]], level)
        coded[[v]] <- level
        if (v %in% ems) labels[[v]] <- paste(v, "=", level)
      }

      roles <- vapply(names(d), function(v) paste(c(if (v == y) "outcome", if (v == a) "exposure", if (v %in% covariates) "covariate",
                                                    if (v %in% ems) "effect modifier"), collapse = ", "), character(1))
      n_em <- function(s, x) vapply(names(d), function(v) if (v %in% ems) sum(d[[v]] == s & d[[a]] == x) else NA_real_, numeric(1))
      cell_min <- pmin(n_em(0, 0), n_em(0, 1), n_em(1, 0), n_em(1, 1))
      store$verification <- list(
        n_all = n_all, n = nrow(d),
        table = data.frame("Variable" = names(d), "Role" = roles, "Type" = types, "Level coded 1" = coded, "Missing (%)" = round(percent_na, 1),
                           "Prevalence in data (%)" = vapply(d, function(x) if (check_binary_numeric(x)) round(100 * mean(x), 1) else NA_real_, numeric(1)),
                           "Smallest exposure by effect modifier count" = cell_min, check.names = FALSE, row.names = NULL)
      )
      prev <- vapply(d[ems], mean, numeric(1))
      store$verification$flag <- ems[prev < 0.05 | prev > 0.95]
      if (any(cell_min == 0, na.rm = TRUE)) {
        showNotification("Positivity violation: an effect modifier stratum has only exposed or only unexposed units. Remove that effect modifier to continue.", type = "error", duration = NULL)
        store$analysis <- NULL
      } else {
        store$analysis <- list(data = d, y = y, a = a, covariates = covariates, ems = ems, labels = labels)
      }
    })

    output$varverify <- renderUI({
      v <- req(store$verification)
      tagList(
        h3("Variable Verification"),
        p(sprintf("%s of %s rows have complete data for the selected variables and will be analyzed (%.1f%% dropped).",
                  format(v$n, big.mark = ","), format(v$n_all, big.mark = ","), 100 * (1 - v$n / v$n_all))),
        if (length(v$flag)) p(style = "background-color: #f8d4d5; padding: 8px;",
          paste("Less than 5% or more than 95% prevalence:", paste(v$flag, collapse = ", "), "- estimates that rely on the smaller stratum may be unstable."))
      )
    })
    output$varverify_table <- renderDT({
      datatable(req(store$verification)$table, rownames = FALSE, options = list(paging = FALSE, searching = FALSE, info = FALSE, scrollX = TRUE))
    })
    output$next_bootstrap_ui <- renderUI({
      req(store$analysis)
      next_button("next_bootstrap", "Set Parameters")
    })

    reactive(input$next_bootstrap) |> bindEvent(input$next_bootstrap)
  })
}
