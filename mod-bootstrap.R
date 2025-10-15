# bootstrap parameter module

bootstrap_ui <- function(id) {
  ns <- NS(id)
  
  tabPanel(
    title = "Set Hyper Parameters", 
    value = ns("tab"),
    tagList(
      div(
        style = "margin-bottom: 50px;",
        h2("Analysis Methods"),
        p("The transportability formula is used to weight the exposure effect in hypothetical populations with the provided effect modifier prevalences. 
          The bootstrap is used in tandem to generate confidence intervals. 
          All exposure effects are weighted by inverse probability of exposure estimates and the corresponding conditional probabilities are estimated by logistic regression."),
        h2("Set Hyper Parameters"),
        
        radioButtons(
          ns("prevalence"),
          "Select prevalence:",
          trad_prevalences,
          width = "100%"
        ),
        textInput(
          ns("custom_prevalence"), 
          "Or enter a custom prevalence:"
        ),
        actionButton(ns("add"), "Add custom prevalence"),
        br(),
        br(),
        radioButtons(
          ns("estimand_type"),
          "Select the type of estimand:",
          c(
            "Risk difference" = "rd",
            "Risk ratio" = "rr",
            "Odds ratio" = "or"
          ),
          width = "100%"
        ),
        numericInput(
          ns("bootstrap_samples"), 
          "Number of bootstrap samples:", 
          100,
          min = 1
        ),
        uiOutput(ns("bootstrap")),
        uiOutput(ns("bootstrap_progress")),
        br(),
        uiOutput(ns("next_results"))
      )
    )
  )
}

bootstrap_server <- function(id, store) {
  moduleServer(id, function(input, output, session) {
    ns <- NS(id)
    
    # add custom prevalence 
    observeEvent(input$add, {
      # check that prevalences includes 0 and 100, if it doesn't throw error
      # if (any(!(c(0, 100) %in% prevalences))) stop("0 and/or 100 are not included in vector of prevalences")
      
      other_val <- req(input$custom_prevalence)
      names(other_val) <- paste0("Custom prevalence: ", input$custom_prevalence)
      updated_values <- append(trad_prevalences, other_val)
      updateRadioButtons(session, "prevalence", choices=updated_values)
    })
    
    # start bootstrap!
    output$bootstrap <- renderUI({
      if (is.null(store$ems)) return()
      tagList(
        actionButton(
          session$ns("bootstrap"),
          " Start Resampling!",
          icon("hand-pointer"),
          class = "btn-success"
        ),
        actionButton(
          session$ns("stop_bootstrap"),
          " Stop Resampling",
          icon("hand-pointer"),
          class = "btn-danger"
        )
      )
    })
    
    interruptor <- AsyncInterruptor$new()
    
    result_val <- reactiveValues(
      ate = NULL,
      ate_confint = NULL,
      statistics = NULL
    )
    running <- reactiveVal(FALSE)
    
    observeEvent(input$bootstrap, {
      store$startup <- Sys.time()
      
      if (running())
        return(NULL)
      running(TRUE)
      
      progress <- AsyncProgress$new(value = 0, message = "Performing resampling framework")
      
      # result_val(NULL)
      
      # reset store
      store$statistics <- NULL
       
      data <- store$data
      y <- store$y
      z <- store$z
      X <- store$X
      P <- store$P
      ems <- store$ems
      prevalences <- store$prevalences <- as.numeric(unlist(strsplit(req(input$prevalence), ",")))
      B <- store$B <- req(input$bootstrap_samples)
      estimand <- store$estimand <- req(input$estimand_type)
      
      # set regression model family based on desired estimand
      if (estimand == "or") {
        family <- "binomial"
      } else if (estimand == "rd") {
        family <- "gaussian"
      } else if (estimand == "rr") {
        family <- "poisson"
      } else {}
      
      # estimate propensity score
      propensity <- ipweights(data, X, z)
      
      store$start_future <- Sys.time()
      fut <- future_promise({ # try future_promise for multi-user 
        progress$inc(0, detail = "Computing ATE.")
        
        # instantiate bootstrap storage structure
        boots <- tibble(em=character(),
                        b=numeric(),
                        q=numeric(),
                        cate=numeric())
        
        ate_estimate <- estimate_ate(data = data, 
                                     y = y, 
                                     z = z, 
                                     X = X, 
                                     estimand = estimand, 
                                     family = family, 
                                     propensity = propensity)
        ate <- ate_estimate[1]
        ate_confint <- ate_estimate[2:3]
        
        # cancel
        interruptor$execInterrupts()
        
        # main computation
        # initialize counters and time storage vectors
        init <- numeric()
        end <- numeric()
        em_counter <- 0
        b_counter <- 0
        n_ems <- ncol(ems)
        n_prevalences <- length(prevalences)
        n_iter <- n_ems * n_prevalences * B
        
        progress$inc(0, detail = "Starting resampling")

        # p <- progressr::progressor(along = names(ems))
        # parallelism
        for (em in names(ems)) {
          em_counter <- em_counter + 1
          b_counter <- 0
          
          adj_X <- X[,setdiff(names(X), em)]
          # adj_X <- generate_adj_X(em, X, P)
          
          for (b in 0:B) {
              
            b_counter <- b_counter + 1
            q_counter <- 0
            
            # bootstrap data (if 0, then don't bootstrap)
            if(b == 0) {
                b_data <- data
            } else {
                b_data <- data[sample(1:nrow(data), size = nrow(data), replace = T),]
            }
            
            b_data <- b_data |> mutate(R = 1)
            
            ipw <- ipweights(b_data, adj_X, z)
            
            for (q in prevalences) {
                
              q_counter <- q_counter + 1
              
              init <- c(init, Sys.time())
              
              cate <- estimate_cate(b_data = b_data,
                                    y = y,
                                    z = z,
                                    em = em,
                                    q = q,
                                    estimand = estimand,
                                    family = family,
                                    propensity = ipw)
              
              boots <- boots |> add_row(em = em,
                                        b = b,
                                        q = q,
                                        cate = cate)
              
              end <- c(end, Sys.time())
              
              time <- round(seconds_to_period(sum(end - init)), 0)
              est <- n_iter*(mean(end[end != 0] - init[init != 0])) - time
              remaining <- round(seconds_to_period(est), 0)
              
              # p(message = sprintf("em: %s | prevalence: %d | bootstrap : %d", em, q, b))
              
              # cancel
              interruptor$execInterrupts()
              
              # update
              progress$inc(1/n_iter, detail = HTML(paste(
                "Execution Time: ", time,
                " | Estimated Time Remaining: ", remaining,
                "Effect Modifier: ", em_counter, "/", n_ems,
                "Bootstrap: ", b, "/", B,
                "Prevalence: ", q_counter, "/", n_prevalences
              )))
            }
          }
        }
        
        progress$inc(1, detail = "Resampling complete.")
        
        statistics <- boots |>
            filter(b != 0) |>
            group_by(em, q) |>
            summarise(ci_lwr = quantile(cate, probs = 0.025),
                      ci_upr = quantile(cate, probs = 0.975))
        
        statistics <- boots %>%
            filter(b == 0) %>%
            select(-b) %>%
            left_join(., statistics)
        
        result <- list(
          ate = ate,
          ate_confint = ate_confint,
          statistics = statistics
        )
        
        return(result)
      }, globals = list(
        data = data,
        y = y,
        z = z, 
        X = X,
        P = P,
        ems = ems,
        family = family,
        prevalences = prevalences,
        B = B,
        propensity = propensity,
        estimand = estimand,
        progress = progress,
        estimate_ate = estimate_ate,
        estimate_cate = estimate_cate,
        # generate_adj_X = generate_adj_X,
        ipweights = ipweights,
        # option4a = option4a,
        interruptor = interruptor,
        p = p
      ), packages = c("lmtest", "sandwich", "boot", "WeightIt", "data.table", "future", "promises", "stringr", "dplyr", "tidyverse", "shiny")) %...>% (function(result) {
        result_val$ate <- result$ate
        result_val$ate_confint <- result$ate_confint
        result_val$statistics <- result$statistics
      })
      
      # show notification on error or user interrupt
      fut <- catch(fut, 
                   function(e) {
                     result_val$ate <- NULL
                     result_val$ate_confint <- NULL
                     result_val$statistics <- NULL
                     print(e$message)
                     showNotification(e$message)
                   })
      
      fut <- finally(fut, function() {
        progress$close()
        running(FALSE)
      })
      
      NULL
    })
    
    observeEvent(input$stop_bootstrap, {
      if (running())
        interruptor$interrupt("Resampling canceled.")
    })
    
    observeEvent(result_val$statistics, {
      store$ate <- result_val$ate
      store$ate_confint <- result_val$ate_confint
      store$statistics <- result_val$statistics
      end_bootstrap <- Sys.time()
      print(store$start_future - store$startup)
      print(end_bootstrap - store$start_future)
      print("added everything to store!")
    })
    
    # move to results tab!
    output$next_results <- renderUI({
      if (is.null(store$statistics)) return()
      actionButton(
        session$ns("next_results"),
        " Next: See Results",
        icon("hand-pointer"),
        class = "btn-outline-primary"
      )
    })
    
    switch_page <- function() {
      ret_val <- reactiveValues(count=0)
      observeEvent(input$next_results, ret_val$count <- ret_val$count + 1)
      return(reactive(ret_val$count))
    }
    switch_page() |> bindEvent(input$next_results)
  })
}