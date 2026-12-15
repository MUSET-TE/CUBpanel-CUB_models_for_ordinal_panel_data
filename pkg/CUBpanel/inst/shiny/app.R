## CUBpanel -- shiny front end.  Launch with CUBpanel::cubpanel_app().
## The interface owns no statistics: every number comes from
## cubpanel_analyse() and is formatted by cubpanel_report(), so the
## interface and the command line produce identical output.

library(shiny)
library(CUBpanel)

options(shiny.maxRequestSize = 64 * 1024^2)
HAS_READXL <- requireNamespace("readxl", quietly = TRUE)
`%||%` <- function(a, b) if (is.null(a)) b else a

read_upload <- function(path, name, sep = "auto", sheet = 1L) {
  ext <- tolower(tools::file_ext(name))
  if (ext %in% c("xlsx", "xls")) {
    if (!HAS_READXL)
      stop("reading .xlsx requires the readxl package")
    as.data.frame(readxl::read_excel(path, sheet = as.integer(sheet)),
                  stringsAsFactors = FALSE)
  } else if (ext == "rds") {
    as.data.frame(readRDS(path))
  } else {
    s <- if (identical(sep, "auto")) {
      l1 <- readLines(path, n = 1L, warn = FALSE)
      cnt <- c(`,` = lengths(regmatches(l1, gregexpr(",", l1))),
               `;` = lengths(regmatches(l1, gregexpr(";", l1))),
               `\t` = lengths(regmatches(l1, gregexpr("\t", l1))))
      names(cnt)[which.max(cnt)]
    } else sep
    utils::read.table(path, header = TRUE, sep = s, quote = "\"",
                      stringsAsFactors = FALSE, check.names = TRUE,
                      comment.char = "", fill = TRUE)
  }
}

guess_role <- function(nms, patterns) {
  for (p in patterns) {
    hit <- grep(p, nms, ignore.case = TRUE, value = TRUE)
    if (length(hit)) return(hit[1])
  }
  nms[1]
}
mk_formula <- function(vars) if (!length(vars)) ~ 1 else stats::reformulate(vars)
.pre <- function(txt) tags$pre(paste(txt, collapse = "\n"))

PANEL_CACHE <- new.env(parent = emptyenv())
demo_panel <- function(which) {
  if (is.null(PANEL_CACHE[[which]]))
    PANEL_CACHE[[which]] <- if (which == "A") cub_sim_panelA() else cub_sim_panelB()
  PANEL_CACHE[[which]]
}
FIG_SIZE <- list(
  waves = c(2200, 1100), within = c(1700, 1200), dispersion = c(1700, 1250),
  weights = c(1700, 1150), ladder = c(1700, 1250), profiles = c(2200, 1100),
  diagnostics = c(2200, 1700), memory = c(2200, 1100))

ui <- fluidPage(
  title = "CUBpanel",
  tags$head(tags$style(HTML("
    body { font-size: 13px; }
    pre  { font-size: 11.5px; line-height: 1.32; background: #fbfbfb;
           border: 1px solid #e3e3e3; padding: 9px; }
    h4   { margin-top: 4px; font-weight: 600; }
    .wellish { background:#f7f7f7; border:1px solid #e3e3e3;
               border-radius:3px; padding:8px 10px; margin-bottom:8px; }
    .card { display:inline-block; border:1px solid #ddd; border-radius:3px;
            padding:6px 11px; margin:0 7px 7px 0; background:#fff;
            min-width:118px; }
    .card .lab { font-size:10.5px; color:#666; text-transform:uppercase; }
    .card .val { font-size:17px; font-weight:600; }
    .flag-ok { color:#1a7f37; } .flag-bad { color:#a40e26; }
  "))),
  titlePanel(div(span("CUBpanel", style = "font-weight:700;"),
                 span(" \u2014 panel CUB models with shelter",
                      style = "font-weight:400; color:#555; font-size:15px;"))),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      div(class = "wellish", h4("1. Data"),
          radioButtons("src", NULL,
                       choices = c("Simulated panel B" = "B",
                                   "Simulated panel A (collapse)" = "A",
                                   "GSS application (shipped)" = "gss",
                                   "Upload a file" = "up"),
                       selected = "B"),
          conditionalPanel(
            "input.src == 'up'",
            fileInput("file", "CSV, TSV, XLSX or RDS",
                      accept = c(".csv", ".txt", ".tsv", ".xlsx", ".xls", ".rds")),
            fluidRow(
              column(6, selectInput("sep", "Separator",
                                    c("auto" = "auto", "comma" = ",",
                                      "semicolon" = ";", "tab" = "\t"))),
              column(6, numericInput("sheet", "Sheet", 1, min = 1, step = 1)))),
          actionButton("load", "Load data", class = "btn-primary btn-sm",
                       width = "100%")),
      div(class = "wellish", h4("2. Column roles"), uiOutput("ui_roles")),
      div(class = "wellish", h4("3. Scale and shelter"), uiOutput("ui_scale")),
      div(class = "wellish", h4("4. The three equations"), uiOutput("ui_eqs")),
      div(class = "wellish", h4("5. Numerical controls"),
          fluidRow(
            column(6, numericInput("Q", "Q (estimation)", 15, 5, 41, 2)),
            column(6, numericInput("Qpred", "Q (prediction)", 31, 5, 61, 2))),
          fluidRow(
            column(6, numericInput("Qtol", "Q tolerance (loglik)", 0.01,
                                   0.001, 10, 0.01)),
            column(6, numericInput("chibarB", "chi-bar draws", 5000, 200,
                                   50000, 100))),
          checkboxInput("refitQ", "Refit selected rung if Q drift > tolerance", TRUE),
          checkboxInput("selfcheck", "Self-checks before fitting", TRUE),
          checkboxInput("rhoaudit", "Correlation audit (profile)", TRUE),
          checkboxInput("prof", "Profile interval for sigma^2_1", TRUE),
          checkboxInput("profgrid", "Profile GRID for sigma^2_1", FALSE),
          checkboxInput("cold", "Cold-start audit of the richest rung", TRUE),
          checkboxInput("oos", "Out-of-sample on the final wave", TRUE),
          numericInput("fitbudget", "Seconds per rung (hard limit)", 1800, 60,
                       36000, 60),
          numericInput("budget", "Seconds per profile (hard limit)", 150, 0,
                       3600, 10)),
      actionButton("run", "Run the analysis", class = "btn-success",
                   width = "100%", icon = icon("play")),
      br(), br(),
      downloadButton("dl_report", "Full report (.txt)", class = "btn-sm"),
      downloadButton("dl_rds", "Analysis object (.rds)", class = "btn-sm")),
    mainPanel(
      width = 9,
      uiOutput("cards"),
      tabsetPanel(
        id = "tabs",
        tabPanel("Data", br(), plotOutput("p_waves", height = "330px"),
                 br(), plotOutput("p_within", height = "330px"),
                 br(), uiOutput("t_data")),
        tabPanel("Dispersion", br(), plotOutput("p_disp", height = "420px"),
                 br(), uiOutput("t_disp"),
                 br(), plotOutput("p_weights", height = "380px"),
                 br(), uiOutput("t_verify")),
        tabPanel("Self-checks", br(), uiOutput("t_checks")),
        tabPanel("Ladder", br(), plotOutput("p_ladder", height = "400px"),
                 br(), uiOutput("t_ladder"), br(), uiOutput("t_chains")),
        tabPanel("Correlation", br(), plotOutput("p_prof", height = "380px"),
                 br(), uiOutput("t_rho"), br(), uiOutput("t_profile")),
        tabPanel("Coefficients", br(), uiOutput("ui_coefpick"),
                 uiOutput("t_coef")),
        tabPanel("Tests", br(), uiOutput("t_tests")),
        tabPanel("Fit", br(), plotOutput("p_diag", height = "640px"),
                 br(), uiOutput("t_fit")),
        tabPanel("Quadrature", br(), uiOutput("t_quad")),
        tabPanel("Subject effects", br(), uiOutput("t_eb")),
        tabPanel("Out-of-sample", br(), uiOutput("t_oos")),
        tabPanel("Memory", br(), plotOutput("p_mem", height = "380px"),
                 br(), uiOutput("t_mem")),
        tabPanel("Timing", br(), uiOutput("t_time")),
        tabPanel("Figures",
                 br(), selectInput("figpick", "Figure",
                                   setNames(names(cub_figure_list()),
                                            cub_figure_list())),
                 downloadButton("dl_fig", "Download PNG", class = "btn-sm"))
      )
    )
  )
)

server <- function(input, output, session) {
  RAW <- reactiveVal(NULL); AN <- reactiveVal(NULL); MSG <- reactiveVal(NULL)

  load_src <- function(src) {
    if (src == "up") {
      req(input$file)
      d <- read_upload(input$file$datapath, input$file$name,
                       input$sep, input$sheet)
      attr(d, "source") <- input$file$name
    } else if (src == "gss") {
      d <- utils::read.csv(system.file("extdata", "gss_panel.csv",
                                       package = "CUBpanel"))
      attr(d, "source") <- "GSS panel (shipped)"
    } else {
      d <- demo_panel(src)
      attr(d, "source") <- paste("simulated panel", src)
    }
    d
  }

  observeEvent(input$load, {
    AN(NULL); MSG(NULL)
    d <- tryCatch(withProgress(message = "Loading", value = 0.5,
                               load_src(input$src)),
                  error = function(e) { MSG(conditionMessage(e)); NULL })
    if (!is.null(d)) RAW(d)
  }, ignoreInit = TRUE)

  observeEvent(TRUE, {
    d <- tryCatch(load_src("B"), error = function(e) NULL)
    if (!is.null(d)) RAW(d)
  }, once = TRUE)

  output$ui_roles <- renderUI({
    d <- RAW(); if (is.null(d)) return(helpText("Load data first."))
    nms <- names(d)
    tagList(
      selectInput("id", "Respondent identifier", nms,
                  guess_role(nms, c("^respond", "^id$", "subject", "unit"))),
      selectInput("time", "Wave identifier", nms,
                  guess_role(nms, c("^period", "^wave", "^time", "^year"))),
      selectInput("resp", "Ordinal response", nms,
                  guess_role(nms, c("^response", "^rating", "^score", "^y$"))))
  })

  output$ui_scale <- renderUI({
    d <- RAW(); req(d, input$resp)
    y <- suppressWarnings(as.integer(as.character(d[[input$resp]])))
    mmax <- if (all(is.na(y))) 7L else max(y, na.rm = TRUE)
    tagList(
      checkboxInput("auto_m", "Resolve m from max(response)", TRUE),
      conditionalPanel("!input.auto_m",
                       numericInput("m", "Scale categories m", mmax, 5, 40, 1)),
      selectInput("cs", "Declared shelter category c", choices = seq_len(mmax),
                  selected = attr(d, "shelter_cat") %||% ceiling(mmax / 2)),
      helpText(HTML(paste0(
        "<small>c is <b>declared</b>, never chosen by maximising the ",
        "likelihood. Observed support: {",
        paste(sort(unique(y[!is.na(y)])), collapse = ","), "}.</small>"))))
  })

  output$ui_eqs <- renderUI({
    d <- RAW(); req(d, input$id, input$time, input$resp)
    cand <- setdiff(names(d), c(input$id, input$time, input$resp))
    fm <- attr(d, "formulas")
    pick <- function(f) if (is.null(f)) character(0) else intersect(all.vars(f), cand)
    tagList(
      selectizeInput("f_feel", "Feeling (phi)", cand, multiple = TRUE,
                     selected = pick(fm$feeling)),
      selectizeInput("f_unc", "Uncertainty (upsilon)", cand, multiple = TRUE,
                     selected = pick(fm$uncertainty)),
      selectizeInput("f_shel", "Shelter (delta)", cand, multiple = TRUE,
                     selected = pick(fm$shelter)),
      radioButtons("random", "Respondent effects",
                   c("feeling and uncertainty (correlated)" = "both",
                     "feeling only" = "feeling"), selected = "both"),
      helpText(HTML("<small>An empty selection leaves that equation with an intercept only.</small>")))
  })

  observeEvent(input$run, {
    d <- RAW(); req(d); MSG(NULL)
    res <- tryCatch(withProgress(message = "CUBpanel", value = 0, {
      D <- cub_prepare(
        d, id = input$id, time = input$time, response = input$resp,
        m = if (isTRUE(input$auto_m)) NULL else input$m,
        feeling = mk_formula(input$f_feel),
        uncertainty = mk_formula(input$f_unc),
        shelter = mk_formula(input$f_shel),
        shelter_cat = as.integer(input$cs),
        random = input$random %||% "both")
      ctl <- cubpanel_control(
        Q = as.integer(input$Q), Qpred = as.integer(input$Qpred),
        Qtol = as.numeric(input$Qtol),
        refit_if_Q_inadequate = isTRUE(input$refitQ),
        selfcheck = isTRUE(input$selfcheck),
        rho_audit = isTRUE(input$rhoaudit),
        rho_budget = as.numeric(input$budget),
        profile = isTRUE(input$prof),
        profile_budget = as.numeric(input$budget),
        profile_grid = isTRUE(input$profgrid),
        profile_grid_budget = as.numeric(input$budget),
        chibar_B = as.integer(input$chibarB),
        cold_start_audit = isTRUE(input$cold),
        oos = isTRUE(input$oos),
        fit_budget = as.numeric(input$fitbudget),
        progress = function(frac, msg) setProgress(value = frac, detail = msg))
      truth <- NULL; re_true <- NULL
      if (identical(attr(d, "panel"), "B")) {
        tr <- attr(d, "truth")
        truth <- CUBpanel:::cub_truth_vector(D, tr)
        attr(truth, "truth_list") <- tr
        re_true <- attr(d, "re")[D$subj, , drop = FALSE]
      }
      cubpanel_analyse(D, ctl, truth = truth, re_true = re_true)
    }), error = function(e) { MSG(conditionMessage(e)); NULL })
    if (!is.null(res)) {
      AN(res); updateTabsetPanel(session, "tabs", selected = "Ladder")
    }
  }, ignoreInit = TRUE)

  output$cards <- renderUI({
    if (!is.null(MSG()))
      return(div(class = "wellish", HTML(sprintf(
        "<span class='flag-bad'><b>Error:</b> %s</span>",
        htmltools::htmlEscape(MSG())))))
    an <- AN()
    if (is.null(an)) {
      d <- RAW()
      return(div(class = "wellish", HTML(sprintf(
        "Loaded: <b>%s</b>%s. Set the roles, declare the shelter category, then press <b>Run the analysis</b>.",
        if (is.null(d)) "nothing yet" else attr(d, "source"),
        if (is.null(d)) "" else sprintf(" (%d rows, %d columns)", nrow(d), ncol(d))))))
    }
    card <- function(lab, val, cls = "") div(
      class = "card", div(class = "lab", lab),
      div(class = paste("val", cls), HTML(val)))
    R <- an$floor[["R"]]
    tagList(
      card("Respondents", an$D$N), card("Est. rows", an$D$n),
      card("Scale m", an$D$m), card("Shelter c", an$D$cs),
      card("Dispersion R", sprintf("%.3f", R), if (R < 1) "flag-bad" else "flag-ok"),
      card("BIC_N selects", an$fits[[an$selected$bicN]]$label),
      card("AIC selects", an$fits[[an$selected$aic]]$label),
      card("Collapse", if (isTRUE(an$verif$collapsed)) "YES" else "no",
           if (isTRUE(an$verif$collapsed)) "flag-bad" else "flag-ok"),
      card("Elapsed", sprintf("%.0f s", an$secs)))
  })

  blk <- function(block) renderUI({
    an <- AN(); if (is.null(an)) return(helpText("Run the analysis first."))
    .pre(cubpanel_report(an, blocks = block)[-(1:4)])
  })
  output$t_data    <- blk("data");    output$t_disp    <- blk("dispersion")
  output$t_verify  <- blk("verify");  output$t_checks  <- blk("checks")
  output$t_ladder  <- blk("ladder");  output$t_chains  <- blk("chains")
  output$t_rho     <- blk("rho");     output$t_profile <- blk("profile")
  output$t_tests   <- blk("tests");   output$t_fit     <- blk("fit")
  output$t_quad    <- blk("quad");    output$t_eb      <- blk("eb")
  output$t_oos     <- blk("oos");     output$t_mem     <- blk("memory")
  output$t_time    <- blk("timing")

  output$ui_coefpick <- renderUI({
    an <- AN(); req(an)
    radioButtons("coefpick", "Rung", inline = TRUE,
                 choices = setNames(names(an$coef),
                                    vapply(an$coef, `[[`, "", "label")),
                 selected = an$primary_coef)
  })
  output$t_coef <- renderUI({
    an <- AN(); if (is.null(an)) return(helpText("Run the analysis first."))
    pick <- input$coefpick %||% an$primary_coef
    sub <- an; sub$coef <- an$coef[pick]
    .pre(cubpanel_report(sub, blocks = "coef")[-(1:4)])
  })

  pl <- function(which) renderPlot({
    an <- AN()
    if (is.null(an)) {
      plot.new(); text(0.5, 0.5, "Press 'Run the analysis'", col = grey(0.4))
      return(invisible())
    }
    cub_draw(an, which)
  })
  output$p_waves <- pl("waves");     output$p_within  <- pl("within")
  output$p_disp  <- pl("dispersion"); output$p_weights <- pl("weights")
  output$p_ladder <- pl("ladder");   output$p_prof    <- pl("profiles")
  output$p_diag  <- pl("diagnostics"); output$p_mem   <- pl("memory")

  output$dl_fig <- downloadHandler(
    filename = function() sprintf("CUBpanel-%s.png", input$figpick),
    content = function(file) {
      an <- AN(); req(an); sz <- FIG_SIZE[[input$figpick]]
      cub_png(cub_draw(an, input$figpick), file, sz[1], sz[2])
    })
  output$dl_report <- downloadHandler(
    filename = function() sprintf("CUBpanel-report-%s.txt",
                                  format(Sys.time(), "%Y%m%d-%H%M%S")),
    content = function(file) { an <- AN(); req(an)
      writeLines(cubpanel_report(an), file) })
  output$dl_rds <- downloadHandler(
    filename = function() "CUBpanel-analysis.rds",
    content = function(file) { an <- AN(); req(an); saveRDS(an, file) })
}

shinyApp(ui, server)
