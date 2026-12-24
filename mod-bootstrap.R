# parameter and resampling module

# Runs in a background R process. For every effect modifier and bootstrap replicate, the exposure model is refit
# and the inverse odds weights are re-estimated. b = 0 is the original data.
run_analysis <- function(input_data, q, B, scale, seed, tick = function(e, b) NULL) {
  set.seed(seed)
  d <- input_data
  cl <- make_cells(d$data, unique(c(d$y, d$a, d$covariates, d$ems)))
  ate <- estimate_ate(cl$cells, cl$id, d$y, d$a, d$covariates, scale)
  boots <- list()
  for (e in d$ems) {
    for (b in 0:B) {
      boots[[length(boots) + 1]] <- estimate_replicate(cl$cells, cl$id, d$y, d$a, e, d$covariates, q, b, scale)
      tick(e, b)
    }
  }
  boots <- do.call(rbind, boots)
  list(scale = scale, q = q, B = B, labels = d$labels, ate = ate,
       effects = summarise_effects(boots),
       curves = effect_curve(boots, scale),
       second_stage = if (scale == "rd") summarise_second_stage(second_stage(boots)),
       stratum_means = boots[boots$b == 0 & boots$q %in% c(0, 100), c("e", "q", "mu1", "mu0")],
       balance = balance_diagnostics(boots))
}

bootstrap_ui <- function(id) {
  ns <- NS(id)
  tabPanel(
    title = "Set Parameters",
    value = ns("tab"),
    div(
      style = "margin-bottom: 50px;",
      h2("Analysis Methods"),
      p("Exposure effects are estimated with inverse probability of exposure weights multiplied by inverse odds weights.
        The exposure model is a logistic regression including the effect modifier, the covariates, and all effect modifier
        by covariate interactions. The inverse odds weights shift the prevalence of the effect modifier to each target prevalence.
        Both are re-estimated in every bootstrap sample, and 95% confidence intervals are bootstrap percentile intervals."),
      h2("Set Parameters"),
      radioButtons(ns("prevalence"), "Select a grid of target prevalences (%):", prevalence_grids,
                   selected = "0, 20, 40, 60, 80, 100", width = "100%"),
      textInput(ns("custom_prevalence"), "Or enter a custom grid (comma-separated; 0 and 100 are always included):"),
      actionButton(ns("add"), "Add custom grid"),
      br(), br(),
      radioButtons(ns("scale"), "Select the effect scale:",
                   c("Risk difference" = "rd", "Risk ratio" = "rr", "Odds ratio" = "or"), width = "100%"),
      numericInput(ns("B"), "Number of bootstrap samples (at least 1,000 is recommended for reporting):", 200, min = 2, step = 1),
      numericInput(ns("seed"), "Random seed:", 2025, step = 1),
      uiOutput(ns("start_ui")),
      br(),
      uiOutput(ns("next_results_ui"))
    )
  )
}

bootstrap_server <- function(id, store) {
  moduleServer(id, function(input, output, session) {
    grids <- reactiveVal(prevalence_grids)

    observeEvent(input$add, {
      q <- parse_prevalences(input$custom_prevalence)
      if (is.null(q)) {
        showNotification("Enter prevalences between 0 and 100 separated by commas.", type = "error")
      } else {
        text <- paste(q, collapse = ", ")
        grids(c(grids()[grids() != text], setNames(text, paste("Custom:", text))))
        updateRadioButtons(session, "prevalence", choices = grids(), selected = text)
      }
    })

    output$start_ui <- renderUI({
      if (is.null(store$analysis)) return(p("Select variables in the 'Upload Data' tab first."))
      tagList(
        actionButton(session$ns("start"), " Start Resampling!", icon("hand-pointer"), class = "btn-success"),
        actionButton(session$ns("stop"), " Stop Resampling", icon("hand-pointer"), class = "btn-danger")
      )
    })

    interruptor <- AsyncInterruptor$new()
    running <- reactiveVal(FALSE)

    # results no longer apply once the data or variables change
    observeEvent(store$analysis, store$results <- NULL, ignoreNULL = FALSE)

    observeEvent(input$start, {
      if (running()) return(NULL)
      B <- input$B; seed <- input$seed; scale <- input$scale
      input_data <- store$analysis
      q <- parse_prevalences(input$prevalence)
      if (!isTRUE(B >= 2 && B == round(B)) || !isTRUE(seed == round(seed))) {
        showNotification("The number of bootstrap samples (at least 2) and the seed must be whole numbers.", type = "error")
        return(NULL)
      }
      if (scale != "rd" && !all(input_data$data[[input_data$y]] %in% c(0, 1))) {
        showNotification("Risk ratios and odds ratios require a binary outcome.", type = "error")
        return(NULL)
      }
      running(TRUE)
      store$results <- NULL
      progress <- AsyncProgress$new(value = 0, message = "Resampling")
      n_iter <- length(input_data$ems) * (B + 1)
      every <- max(1, floor(n_iter / 50)) # limit progress messages

      fut <- future_promise({
        i <- 0
        run_analysis(input_data, q, B, scale, seed, tick = function(e, b) {
          i <<- i + 1
          if (i %% every == 0) {
            interruptor$execInterrupts()
            progress$set(value = i / n_iter, detail = paste0(input_data$labels[[e]], ", bootstrap sample ", b, " of ", B))
          }
        })
      }, seed = TRUE, globals = list(
        input_data = input_data, q = q, B = B, scale = scale, seed = seed, n_iter = n_iter, every = every,
        progress = progress, interruptor = interruptor, run_analysis = run_analysis,
        make_cells = make_cells, cell_counts = cell_counts, bt = bt, ps_formula = ps_formula, fit_ps = fit_ps,
        ip_weights = ip_weights, inverse_odds_weights = inverse_odds_weights, contrast = contrast,
        transported_means = transported_means, estimate_replicate = estimate_replicate, estimate_ate = estimate_ate,
        summarise_effects = summarise_effects, second_stage = second_stage,
        summarise_second_stage = summarise_second_stage, effect_curve = effect_curve,
        balance_diagnostics = balance_diagnostics
      ), packages = c("ipc", "shiny"))

      fut <- then(fut, onFulfilled = function(result) {
        # discard if the variables changed while this was running
        if (identical(isolate(store$analysis), input_data)) store$results <- result
      }, onRejected = function(e) {
        showNotification(conditionMessage(e), type = "error", duration = NULL)
      })
      finally(fut, function() {
        progress$close()
        running(FALSE)
      })
      NULL
    })

    observeEvent(input$stop, if (running()) interruptor$interrupt("Resampling canceled."))

    output$next_results_ui <- renderUI({
      if (is.null(store$results)) return()
      actionButton(session$ns("next_results"), " Next: See Results", icon("hand-pointer"), class = "btn-outline-primary")
    })

    reactive(input$next_results) |> bindEvent(input$next_results)
  })
}
