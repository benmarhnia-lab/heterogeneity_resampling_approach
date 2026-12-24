# main UI

ui <- htmltools::tagQuery(navbarPage(
  title = "From Subgroups to Population Composition: A Transportability Approach to Effect Heterogeneity",
  id = "navbar",
  theme = bs_theme(bootswatch = "zephyr", version = 5),
  collapsible = TRUE,
  padding = 10,
  
  tags$head(
    tags$style(HTML("div.container-fluid { width: 97%; } h3 { padding-top: 40px; }
                    .navbar .navbar-brand, .navbar .nav-link { color: #fff !important; }
                    .navbar .navbar-brand { font-size: 0.95rem; white-space: normal; }"))
  ),
  
  about_ui(id = "module_about"),
  data_ui(id = "module_data"),
  bootstrap_ui(id = "module_bootstrap"),
  results_ui(id = "module_results")
))$
  find(".navbar")$
  toggleClass("navbar-default bg-primary")$
  addAttrs(`data-bs-theme` = "dark")$
  allTags()