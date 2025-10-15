# landing page/about module

about_ui <- function(id) {
  ns <- NS(id)
  
  tabPanel(
    title = "About",
    value = ns("tab"),
    tagList(
      div(
        style = "margin-bottom: 50px;",
        h2("Transparent Inference of Heterogeneity Through Resampling"),
        p("This method estimates the exposure effect in hypothetical populations with different effect modifier prevalences using the transportability formula (Westreich et al., 2017) and resampling.
          Three key results are provided:"),
        tags$ul(
            tags$li("1) Efficient identification of heterogeneous and vulnerable populations"),
            tags$li("2) Estimation of the change in the exposure effect attributable to an increase in the prevalence of an effect modifier"),
            tags$li("3) Ranking of effect measures across multiple effect modifiers considering intersectional vulnerabilities")
        ),
        h3("How to use the Shiny App"),
        tags$ul(
          tags$li("In the 'Upload Data' tab, upload your dataset and select variables for analysis."),
          tags$li("In the 'Set Hyper Parameters' tab, set your parameters for the resampling process."),
          tags$li("In the 'Results' tab, view and download plots and tables about your effect modifiers by prevalence value.")
        ),
        p("Please submit any feedback or questions to ", a(href="https://forms.gle/5e2kCDpNN2VvVkSd7", "this form", .noWS = "outside"), ". Thank you!"),
        actionButton(ns("start"),
                     " Start Analyzing!",
                     icon("hand-pointer"),
                     class = "btn-primary")
      )
    )
  )
}

about_server <- function(id, store) {
  moduleServer(id, function(input, output, session) {
    ns <- NS(id)
    
    switch_page <- function() {
      ret_val <- reactiveValues(count = 0)
      observeEvent(input$start, ret_val$count <- ret_val$count + 1)
      return(reactive(ret_val$count))
    }
    switch_page() |> bindEvent(input$start)
  })
}