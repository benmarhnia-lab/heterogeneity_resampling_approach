# results module

results_ui <- function(id) {
  ns <- NS(id)
  
  tabPanel(
    title = "Results",
    value = ns("tab"),
    tagList(
      div(
        style = "margin-bottom: 50px;",
        h2("Results"),
        uiOutput(ns("plot_panel")),
        uiOutput(ns("em_prevalence")),
        DT::dataTableOutput(ns("em_prevalence_table")),
        uiOutput(ns("download_em_prevalence_table")),
        br(),
        uiOutput(ns("regression_coefficients")),
        DT::dataTableOutput(ns("regression_coefficients_table")),
        uiOutput(ns("download_regression_coefficients_table")),
        br()
      )
    )
  )
}


results_server <- function(id, store) {
  moduleServer(id, function(input, output, session) {
    ns <- NS(id)
    
    compute_plot_results <- reactive({
      statistics <- store$statistics
      ate <- store$ate
      ate_confint <- store$ate_confint
      prevalences <- store$prevalences
      
      store$em_prevalence_table <- NULL
      store$regression_coefficients_table <- NULL
        
    # ranking of exposure effects by effect modifier and prevalence
    em_prevalence_table <- statistics |>
      arrange(desc(abs(cate))) |>
      mutate(across(c(cate, ci_lwr, ci_upr), \(x) round(x, 3))) %>%
      dplyr::rename(
        "Effect Modifier" = em,
        "Prevalence" = q,
        "Estimate" = cate,
        "Lower 95% CI" = ci_lwr,
        "Upper 95% CI" = ci_upr
      )
    
    em_prevalence_table["Estimate Sorter"] <- abs(em_prevalence_table["Estimate"])
    em_prevalence_table["Lower 95% CI Sorter"] <- abs(em_prevalence_table["Lower 95% CI"])
    em_prevalence_table["Upper 95% CI Sorter"] <- abs(em_prevalence_table["Upper 95% CI"])
    
    # table of regression coefficients
    regression_coefficients_table <- statistics |>
      group_by(em) |>
      group_modify(~ broom::tidy(lm(cate ~ q, data = .x))) |>
      filter(term != "(Intercept)") |>
      select(em, estimate, p.value) |>
      arrange(desc(abs(estimate))) %>%
      mutate(estimate = round(estimate, 5),
             p.value = ifelse(p.value < 0.001, "<0.001", as.character(round(p.value, 3)))) %>%
      dplyr::rename(
        "Effect Modifier" = em,
        "Coefficient Estimate" = estimate,
        "P-value" = p.value
      )
    
    regression_coefficients_table["Coefficient Sorter"] <- abs(regression_coefficients_table["Coefficient Estimate"])
    
    store$em_prevalence_table <- em_prevalence_table
    store$regression_coefficients_table <- regression_coefficients_table
  
    })
    
    base_plot <- reactive({
      store$plot <- NULL
      store$y_min <- NULL
      store$y_max <- NULL
      
      y_min <- min(c(store$statistics$cate, store$ate_confint[1]))
      y_max <- max(c(store$statistics$cate, store$ate_confint[2]))
      plot <- ggplot() +
        scale_x_continuous(breaks = store$prevalences, limits = c(min(store$prevalences), max(store$prevalences))) +
        scale_y_continuous(limits = c(y_min, y_max)) + 
        theme_bw() + 
        labs(
          x="Prevalence",
          title="Exposure Effect Estimates by Prevalence",
          color="Effect Modifier"
        )
      
      if (store$estimand == "or") {
        plot <- plot +
          ylab("Exposure Effect (odds ratio)")
      } else if (store$estimand == "rd") {
        plot <- plot +
          ylab("Exposure Effect (risk difference)")
      } else if (store$estimand == "rr") {
        plot <- plot +
          ylab("Exposure Effect (risk ratio)")
      } else {}
      
      store$plot <- plot
      store$y_min <- y_min
      store$y_max <- y_max
    })
    
    output$plot_panel <- renderUI({
      if (is.null(store$statistics)) return()
      compute_plot_results()
      sidebarLayout(
        sidebarPanel(
          uiOutput(session$ns("plot_options"))
        ),
        mainPanel(
          plotlyOutput(session$ns("plot"))
        )
      )
    })
    
    # create sidebar
    output$plot_options <- renderUI({
      if (is.null(store$statistics)) return()
      tagList(
        p(paste0(sprintf("Observed ATE: %s with 95%% CI (%s, %s)", round(store$ate, 5), round(store$ate_confint[1], 5), round(store$ate_confint[2], 5)))),
        checkboxInput(session$ns("show_ate"), "Show ATE on plot", value = TRUE),
        pickerInput(session$ns("select_ems"), "Effect Modifiers: ", choices = unique(store$statistics$em), selected = unique(store$statistics$em), multiple = TRUE, options = list(`actions-box` = TRUE)),
        hr()
      )
    })
    
    # add to remainder of plot
    output$plot <- renderPlotly({
      if (is.null(store$statistics)) return()
      req(!is.null(input$show_ate))
      # req(!is.null(input$select_ems))
      
      base_plot()
      p <- store$plot
      
      if(input$show_ate) {
        p <- p + 
          geom_rect(aes(
            xmin = min(store$prevalences), xmax = max(store$prevalences),
            ymin = store$ate_confint[1], ymax = store$ate_confint[2],
            text = sprintf("ATE upper 95%% CI: %s\nATE lower 95%% CI: %s", round(store$ate_confint[2], 5), round(store$ate_confint[1], 5))
          ), color = "grey", alpha = 0.2) +
          geom_text(aes(
            x = -5,
            y = store$ate,
            label = "ATE",
            text = sprintf("ATE: %s", round(store$ate, 5))
          )) +
          geom_segment(aes(
            x = 0, xend = 100,
            y = store$ate, yend = store$ate,
            text = sprintf("ATE: %s", round(store$ate, 5))
          )) 
      }
      
      if(length(input$select_ems) > 0) {
        cls <- rep(c(brewer.pal(8,"Dark2"), 
                     brewer.pal(10, "Paired"), 
                     brewer.pal(12, "Set3"), 
                     brewer.pal(8,"Set2"), 
                     brewer.pal(9, "Set1"), 
                     brewer.pal(8, "Accent"),  
                     brewer.pal(9, "Pastel1"),  
                     brewer.pal(8, "Pastel2")),4)
        cls_names <- unique(store$statistics$em)
        em_cols = cls[1:length(cls_names)]
        names(em_cols) = cls_names
        
        selected_statistics <- store$statistics %>%
          filter(em %in% input$select_ems)
        
        p <- p + 
          geom_point(data=selected_statistics,
                     aes(x=q, y=cate, group=em,
                         color=em,
                         text = sprintf("Prevalence: %s \nExposure Effect: %s \nEffect Modifier: %s", q, round(cate, 5), em))) +
          geom_line(data=selected_statistics,
                    aes(x=q, y=cate, group=em,
                        color=em)) +
          scale_color_manual(values = em_cols) + 
          scale_alpha(guide = "none") +
          scale_linetype_identity(guide = "none")
      }
      p <- ggplotly(p, tooltip = "text")

      # remove the redundant legend items
      if (length(input$select_ems) > 0){
        unique_em <- length(input$select_ems)

        for (i in 1:unique_em) {
          i <- if(input$show_ate) i + 3 else i
          curr_em <- strsplit(p$x$data[[i]]$name, ",")[[1]][1]
          for (j in seq(if(input$show_ate) unique_em + 4 else unique_em + 1, length(p$x$data))) {
            loop_em <- strsplit(p$x$data[[j]]$name, ",")[[1]][1]
            if (curr_em == loop_em) {
              p$x$data[[j]]$legendgroup <- p$x$data[[i]]$legendgroup
              p$x$data[[j]]$showlegend <- FALSE
            }
          }
          p$x$data[[i]]$name <- strsplit(curr_em, "\\(")[[1]][2]
        }
      }

      p
    })
    
    # show em_prevalence_table
    output$em_prevalence <- renderUI({
      if (is.null(store$statistics)) return()
      else {
        tagList(
          h3("Exposure Effect Estimates by Prevalence and Effect Modifier")
        )
      }
    })
    
    output$em_prevalence_table <- DT::renderDataTable(DT::datatable(
      store$em_prevalence_table, 
      rownames = F, 
      options = list(
        columnDefs = list(
          list(orderData = 5, targets = 2),
          list(orderData = 6, targets = 3),
          list(orderData = 7, targets = 4),
          list(visible = FALSE, targets = c(5, 6, 7))
        ),
        scrollX = T, 
        scrollY = "200px"
      )
    ))
    
    # download em_prevalence_table
    output$download_em_prevalence_table <- renderUI({
      if (is.null(store$em_prevalence_table)) return()
      downloadButton(ns("download_em_prevalence_table_button"), "Download")
      downloadHandler(
        filename = function() {"em_prevalence_table.csv"},
        content = function(fname) {
          write.csv(store$em_prevalence_table, fname)
        }
      )
    })
    
    # show regression_coefficients_table
    output$regression_coefficients <- renderUI({
      if (is.null(store$regression_coefficients_table)) return()
      tagList(
        h3("Linear Regression Coefficients of CATEs on Prevalence by Effect Modifier")
      )
    })
    
    output$regression_coefficients_table <- DT::renderDataTable(DT::datatable(
      store$regression_coefficients_table, 
      rownames = F, 
      options=list(
        columnDefs = list(
          list(orderData = 3, targets = 1),
          list(visible = FALSE, targets = 3)
        ),
        scrollX=T, 
        scrollY="200px",
        rowCallback = JS(
         "function (row, data, displayNum, displayIndex, dataIndex) {",
         "var row_name = 'This value means that a one unit increase in the prevalence of ' + data[0] + ' changes the CATE by ' + data[1] + '.';",
         "$(row).find('td').attr('title', row_name);",
         "}"
        )
      )
    ))
    
    # download regression_coefficients_table
    output$download_regression_coefficients_table <- renderUI({
      if (is.null(store$regression_coefficients_table)) return()
      downloadButton(ns("download_regression_coefficients_table_button"), "Download")
      downloadHandler(
        filename = function() {"regression_coefficients_table.csv"},
        content = function(fname) {
          write.csv(store$regression_coefficients_table, fname)
        }
      )
    })
  })
}