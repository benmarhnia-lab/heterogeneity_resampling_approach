# results module

results_ui <- function(id) {
  ns <- NS(id)
  tabPanel(
    title = "Results",
    value = ns("tab"),
    div(style = "margin-bottom: 50px;", h2("Results"), uiOutput(ns("results")))
  )
}

results_server <- function(id, store) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns
    res <- reactive(req(store$results))
    scale_name <- reactive(scale_labels[[res()$scale]])
    em_label <- function(e) unname(res()$labels[e])

    output$results <- renderUI({
      if (is.null(store$results)) return(p("Run the resampling in the 'Set Parameters' tab to see results."))
      r <- res()
      rd <- r$scale == "rd"
      tagList(
        sidebarLayout(
          sidebarPanel(
            p(sprintf("Average treatment effect (ATE) in the study sample (%s): %s, 95%% CI (%s, %s)", scale_name(),
                      signif(r$ate[["estimate"]], 3), signif(r$ate[["ci_lwr"]], 3), signif(r$ate[["ci_upr"]], 3))),
            p("The ATE corresponds to the population-level effect at the prevalence of each effect modifier observed in the study sample.
              Its confidence interval uses robust (sandwich) standard errors."),
            checkboxInput(ns("show_ate"), "Show ATE on plot", value = TRUE),
            checkboxInput(ns("show_bands"), "Show 95% confidence bands", value = TRUE),
            pickerInput(ns("select_ems"), "Effect modifiers:", choices = setNames(names(r$labels), r$labels),
                        selected = names(r$labels), multiple = TRUE, options = list(`actions-box` = TRUE))
          ),
          mainPanel(plotlyOutput(ns("plot")))
        ),
        p(if (rd) "Lines are the second-stage linear regressions; bands are pointwise 95% bootstrap percentile intervals."
          else "Lines are computed by mixing the stratum-specific counterfactual means, because the effect is a known nonlinear function of prevalence on this scale. Bands are pointwise 95% bootstrap percentile intervals."),

        h3("Exposure Effects Ranked by Estimate"),
        p("The ranking is descriptive. Confidence intervals are pointwise and not adjusted for multiple comparisons, and the most
          extreme estimates may overstate the corresponding effects."),
        DTOutput(ns("effects_table")), br(), downloadButton(ns("download_effects"), "Download"),

        if (rd) tagList(
          h3("Second-Stage Linear Regression of Exposure Effects on Prevalence"),
          p("The slope is the change in the population-level risk difference per one percentage point increase in prevalence. The
            intercept is the effect at 0% prevalence. Confidence intervals are from refitting the regression in each bootstrap sample.")
        ) else tagList(
          h3("Stratum-Specific Counterfactual Means"),
          p("A linear second-stage regression is not reported because the effect is not linear in prevalence on this scale. The effect at
            prevalence p is obtained by mixing these means with weights p and 1 - p within each exposure level and then taking the ratio.")
        ),
        DTOutput(ns("model_table")), br(), downloadButton(ns("download_model"), "Download"),

        h3("Balance Diagnostics"),
        p("Weighted prevalence of the effect modifier among exposed (p1) and unexposed (p0) units compared with the target prevalence (p),
          as proportions. Values are maxima over the target prevalences and should be close to 0. Larger values suggest that the exposure
          model does not balance the effect modifier."),
        DTOutput(ns("balance_table")), br(), downloadButton(ns("download_balance"), "Download")
      )
    })

    colors <- reactive({
      e <- names(res()$labels)
      setNames(rep(c(brewer.pal(8, "Dark2"), brewer.pal(9, "Set1")), length.out = length(e)), e)
    })

    output$plot <- renderPlotly({
      r <- res()
      req(!is.null(input$show_ate), !is.null(input$show_bands))
      p <- plot_ly()
      for (e in intersect(names(r$labels), input$select_ems)) {
        cv <- r$curves[r$curves$e == e, ]; pt <- r$effects[r$effects$e == e, ]
        col <- colors()[[e]]; lab <- r$labels[[e]]
        if (input$show_bands) p <- add_ribbons(p, x = cv$q, ymin = cv$ci_lwr, ymax = cv$ci_upr, legendgroup = e, showlegend = FALSE,
                                               hoverinfo = "skip", line = list(width = 0), fillcolor = toRGB(col, 0.15))
        p <- add_lines(p, x = cv$q, y = cv$fit, legendgroup = e, name = lab, line = list(color = col), hoverinfo = "skip")
        p <- add_markers(p, x = pt$q, y = pt$estimate, legendgroup = e, showlegend = FALSE, marker = list(color = col, size = 8),
                         text = sprintf("%s<br>Prevalence: %s%%<br>Effect: %s (%s, %s)", lab, pt$q, signif(pt$estimate, 3),
                                        signif(pt$ci_lwr, 3), signif(pt$ci_upr, 3)), hoverinfo = "text")
      }
      if (input$show_ate) p <- add_lines(p, x = c(0, 100), y = rep(r$ate[["estimate"]], 2), name = "ATE",
                                         line = list(color = "#8c8c8c", width = 3), hoverinfo = "name+y")
      layout(p, title = "Exposure Effect Estimates by Prevalence",
             xaxis = list(title = "Prevalence (%)", tickvals = r$q),
             yaxis = list(title = paste0("Exposure effect (", scale_name(), ")")))
    })

    # full precision tables (downloaded); displayed tables are rounded
    effects_data <- reactive({
      r <- res()
      x <- data.frame("Effect Modifier" = em_label(r$effects$e), "Prevalence" = r$effects$q, "Estimate" = r$effects$estimate,
                      "Lower 95% CI" = r$effects$ci_lwr, "Upper 95% CI" = r$effects$ci_upr, check.names = FALSE)
      ate <- data.frame("Average treatment effect in the study sample", NA, r$ate[["estimate"]], r$ate[["ci_lwr"]], r$ate[["ci_upr"]])
      x <- rbind(x, setNames(ate, names(x)))
      x <- x[order(-x$Estimate), ]
      rownames(x) <- NULL
      x
    })
    model_data <- reactive({
      r <- res()
      if (r$scale == "rd") {
        s <- r$second_stage
        data.frame("Effect Modifier" = em_label(s$e),
                   "Term" = ifelse(s$term == "intercept", "Intercept (prevalence = 0%)", "Prevalence (per 1 percentage point)"),
                   "Estimate" = s$coefficient, "Lower 95% CI" = s$ci_lwr, "Upper 95% CI" = s$ci_upr, check.names = FALSE)
      } else {
        s <- r$stratum_means
        data.frame("Effect Modifier" = em_label(s$e), "Stratum" = ifelse(s$q == 0, "Absent (0%)", "Present (100%)"),
                   "Mean if exposed" = s$mu1, "Mean if unexposed" = s$mu0, check.names = FALSE)
      }
    })
    balance_data <- reactive({
      b <- res()$balance
      data.frame("Effect Modifier" = em_label(b$e), "Max |p1 - p0|" = b$max_abs_p1_minus_p0,
                 "Max |p1 - p|" = b$max_abs_p1_minus_target, "Max |p0 - p|" = b$max_abs_p0_minus_target, check.names = FALSE)
    })

    show_table <- function(x, cols, digits, signif = FALSE) {
      d <- datatable(x, rownames = FALSE, options = list(paging = FALSE, searching = FALSE, info = FALSE, scrollX = TRUE, scrollY = "420px", scrollCollapse = TRUE))
      if (signif) formatSignif(d, cols, digits) else formatRound(d, cols, digits)
    }
    output$effects_table <- renderDT(show_table(effects_data(), 3:5, 3))
    output$model_table <- renderDT(if (res()$scale == "rd") show_table(model_data(), 3:5, 5) else show_table(model_data(), 3:4, 4))
    output$balance_table <- renderDT(show_table(balance_data(), 2:4, 2, signif = TRUE))

    download <- function(name, data) downloadHandler(
      filename = function() paste0(name, ".csv"),
      content = function(file) write.csv(data(), file, row.names = FALSE, na = "")
    )
    output$download_effects <- download("exposure_effects", effects_data)
    output$download_model <- download("second_stage_or_stratum_means", model_data)
    output$download_balance <- download("balance_diagnostics", balance_data)
  })
}
