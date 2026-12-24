# landing page/about module

about_ui <- function(id) {
  ns <- NS(id)
  
  tabPanel(
    title = "About",
    value = ns("tab"),
    tagList(
      div(
        style = "margin-bottom: 50px;",
        h2("From Subgroups to Population Composition: A Transportability Approach to Effect Heterogeneity"),
        p("This app estimates how the population-level effect of a binary exposure would differ in hypothetical populations
          with different prevalences of a binary effect modifier. The distribution of the other characteristics given the
          effect modifier is held fixed, so differences across prevalences reflect the effect modifier together with the
          characteristics that accompany it, not the effect of changing the effect modifier alone."),
        p("Two results are provided:"),
        tags$ol(
          tags$li("The change in the population-level exposure effect associated with an increase in the prevalence of an effect modifier."),
          tags$li("A descriptive ranking of effect estimates across effect modifiers and prevalences.")
        ),
        h3("How to use the app"),
        tags$ul(
          tags$li("In the 'Upload Data' tab, load the synthetic sample data or upload a dataset, then select variables."),
          tags$li("In the 'Set Parameters' tab, choose the target prevalences, effect scale, and number of bootstrap samples."),
          tags$li("In the 'Results' tab, view and download the plot data and tables.")
        ),
        h3("Scope"),
        tags$ul(
          tags$li("Effect modifiers must be binary, and each is analyzed separately. Categorical, continuous, and joint effect modifiers are not supported."),
          tags$li("Survey weights and clustered sampling are not supported, and rows with missing values in the selected variables are dropped."),
          tags$li("Confounders, positivity, and the plausibility of the causal assumptions need to be assessed by the analyst.")
        ),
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
    reactive(input$start) |> bindEvent(input$start)
  })
}