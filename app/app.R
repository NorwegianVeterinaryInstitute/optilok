library(shiny)
library(bslib)
library(leaflet)
library(DT)
library(httr2)
library(jsonlite)

# .qdata uploads exceed Shiny's 5 MB default.
options(shiny.maxRequestSize = 30 * 1024^2)

strip_gen <- function(x) sub("_gen\\d+$", "", x)

api_get <- function(base, path) {
  tryCatch(
    request(paste0(base, path)) |> req_perform() |> resp_body_json(),
    error = function(e) NULL
  )
}

api_post <- function(base, path, body) {
  tryCatch(
    {
      resp <- request(paste0(base, path)) |>
        req_body_json(body) |>
        req_error(is_error = \(r) FALSE) |>
        req_perform()
      parsed <- tryCatch(
        resp_body_json(resp, simplifyVector = FALSE),
        error = function(e) NULL
      )
      if (resp_status(resp) >= 400L) {
        list(error = parsed$error %||% resp_body_string(resp))
      } else {
        parsed
      }
    },
    error = function(e) list(error = conditionMessage(e))
  )
}

flatten_farms <- function(lst) {
  if (is.null(lst) || length(lst) == 0) {
    return(NULL)
  }
  farms <- names(lst)
  get_field <- function(field) {
    vapply(
      farms,
      function(f) as.numeric(lst[[f]][[field]] %||% NA_real_),
      numeric(1)
    )
  }
  data.frame(
    farm_id = farms,
    lok_nr = strip_gen(farms),
    inf_3_months = get_field("inf_3_months"),
    inf_6_months = get_field("inf_6_months"),
    inf_12_months = get_field("inf_12_months"),
    inf_24_months = get_field("inf_24_months"),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

# Production-zone (PO) borders from po.rds next to app.R, an sf object with
# one single-ring WGS84 polygon per zone. The rings are read as plain
# coordinates so drawing them needs no sf. NULL if the file is absent.
load_po_zones <- function(path = "po.rds") {
  if (!file.exists(path)) {
    return(NULL)
  }
  po <- readRDS(path)
  lapply(seq_len(nrow(po)), function(i) {
    ring <- unclass(po$geometry[[i]])[[1]]
    list(
      lng = ring[, 1],
      lat = ring[, 2],
      label = sprintf(
        "PO %d: %s (traffic light: %s)",
        po$id[i],
        po$name[i],
        po$status[i]
      )
    )
  })
}

po_zones <- load_po_zones()

# httr2's resp_body_json() defaults to simplifyVector = FALSE, so a JSON array
# of {lok_nr, lat, lon} objects arrives as a list of lists, not a data.frame.
locations_to_df <- function(lst) {
  if (is.null(lst) || length(lst) == 0) {
    return(NULL)
  }
  data.frame(
    lok_nr = vapply(lst, function(x) as.character(x$lok_nr), character(1)),
    lat = vapply(lst, function(x) as.numeric(x$lat), numeric(1)),
    lon = vapply(lst, function(x) as.numeric(x$lon), numeric(1)),
    stringsAsFactors = FALSE
  )
}

# ── UI ────────────────────────────────────────────────────────────────────────

ui <- page_sidebar(
  title = "optilok — epidemic spread simulation",
  theme = bs_theme(bootswatch = "flatly"),

  sidebar = sidebar(
    width = 290,

    textOutput("status_msg"),
    fileInput(
      "qs_upload",
      "Upload simulation data (.qdata)",
      accept = ".qdata"
    ),

    hr(),

    textInput(
      "base_url",
      "Or connect to an API",
      value = "http://localhost:8000"
    ),
    actionButton(
      "connect",
      "Connect",
      class = "btn-sm btn-secondary w-100 mb-1"
    ),

    hr(),

    selectInput("lokStart", "Starting farm (lokStart)", choices = NULL),
    selectInput("mndStart", "Start month (mndStart)", choices = NULL),
    textOutput("months_msg"),
    numericInput(
      "predMnder",
      "Months to simulate",
      value = 5,
      min = 1,
      max = 48
    ),

    radioButtons(
      "nbr_type",
      "Neighbourhood by",
      choices = c("Radius (km)" = "km", "Production zone (PO)" = "po"),
      inline = TRUE
    ),
    conditionalPanel(
      "input.nbr_type == 'km'",
      numericInput("innenKm", "Radius (km)", value = 30, min = 1)
    ),
    conditionalPanel(
      "input.nbr_type == 'po'",
      numericInput("PO", "Production zone", value = 1, min = 1)
    ),

    numericInput("antallTestes", "Tests at stamp-out", value = 5, min = 1),
    numericInput(
      "tidTilUtslaktet",
      "Months to depopulation",
      value = 2,
      min = 1
    ),
    numericInput("sims", "Simulations", value = 10000, min = 10000),

    selectInput("disease", "Disease", choices = c("PD", "ISA")),
    selectInput(
      "contact_mode",
      "Contact mode",
      choices = c(
        "Distance_only",
        "Distance_only_2020",
        "hydro_Yearly",
        "hydro_Monthly"
      )
    ),

    actionButton("run", "Run simulation", class = "btn-primary w-100 mt-2"),
    textOutput("run_msg")
  ),

  card(
    full_screen = TRUE,
    card_body(padding = 0, leafletOutput("map", height = "540px")),
    card_footer(
      radioButtons(
        "horizon",
        "Time horizon",
        choices = c(
          "3 months" = "inf_3_months",
          "6 months" = "inf_6_months",
          "12 months" = "inf_12_months",
          "24 months" = "inf_24_months"
        ),
        selected = "inf_3_months",
        inline = TRUE
      )
    )
  ),

  card(
    full_screen = TRUE,
    card_header("Farms by infection risk"),
    card_body(DTOutput("farms_table"))
  )
)

# ── Server ────────────────────────────────────────────────────────────────────

server <- function(input, output, session) {
  rv <- reactiveValues(
    meta = NULL,
    sim_data = NULL,
    mode = "direct",
    results = NULL,
    run_lokStart = NULL,
    status_msg = "",
    run_msg = ""
  )

  output$status_msg <- renderText(rv$status_msg)
  output$run_msg <- renderText(rv$run_msg)

  # ── Direct mode: load sim_data in-process, no API needed ─────────────────

  metadata_from_sim_data <- function(sim_data) {
    list(
      farms = rownames(sim_data$aLaksOgOrretAlle),
      months = colnames(sim_data$aLaksOgOrretAlle),
      zones = sort(unique(sim_data$zone_data$sone)),
      locations = data.frame(
        lok_nr = as.character(sim_data$zone_data$LokNr),
        lat = sim_data$zone_data$Latitude_WGS84,
        lon = sim_data$zone_data$Longitude_WGS84,
        stringsAsFactors = FALSE
      )
    )
  }

  load_direct <- function(sim_data, source_label) {
    rv$sim_data <- sim_data
    rv$mode <- "direct"
    meta <- metadata_from_sim_data(sim_data)
    rv$meta <- meta
    updateSelectInput(session, "lokStart", choices = meta$farms)
    rv$status_msg <- paste0(
      source_label,
      ". ",
      length(meta$farms),
      " farms loaded."
    )
  }

  # Zero-config default: bundled demo data, no upload or API needed to start.
  observe({
    if (is.null(isolate(rv$meta))) {
      sd <- optilok::load_simulation_data_qs2(
        system.file("testdata", "demo.qdata", package = "optilok")
      )
      load_direct(sd, "Using bundled demo data")
    }
  })

  observeEvent(input$qs_upload, {
    req(input$qs_upload)
    result <- tryCatch(
      list(
        ok = TRUE,
        sim_data = optilok::load_simulation_data_qs2(input$qs_upload$datapath)
      ),
      error = function(e) list(ok = FALSE, error = conditionMessage(e))
    )
    if (isTRUE(result$ok)) {
      load_direct(
        result$sim_data,
        paste0("Using uploaded file: ", input$qs_upload$name)
      )
    } else {
      rv$status_msg <- paste("Failed to load uploaded file:", result$error)
    }
  })

  # ── HTTP mode: connect to a running plumber2 API ──────────────────────────

  fetch_meta <- function(base) {
    health <- api_get(base, "/health")
    if (is.null(health)) {
      rv$status_msg <- "Cannot reach API at that URL."
      return(FALSE)
    }
    meta <- api_get(base, "/metadata?full=true")
    if (is.null(meta)) {
      rv$status_msg <- "API reachable but /metadata failed."
      return(FALSE)
    }
    meta$locations <- locations_to_df(meta$locations)
    rv$meta <- meta
    rv$mode <- "http"
    updateSelectInput(session, "lokStart", choices = meta$farms)
    rv$status_msg <- paste0("Connected. ", length(meta$farms), " farms loaded.")
    TRUE
  }

  observeEvent(input$connect, {
    fetch_meta(trimws(input$base_url))
  })

  # ── Valid start months for the chosen farm and horizon ───────────────────

  start_months <- reactive({
    req(rv$meta, input$lokStart, input$predMnder)
    pred <- as.integer(input$predMnder)
    if (identical(rv$mode, "direct")) {
      optilok::available_start_months(rv$sim_data, input$lokStart, pred)
    } else {
      resp <- api_get(
        trimws(input$base_url),
        paste0(
          "/months?lokStart=",
          utils::URLencode(input$lokStart, reserved = TRUE),
          "&predMnder=",
          pred
        )
      )
      unlist(resp$months)
    }
  })

  observe({
    months <- start_months()
    current <- isolate(input$mndStart)
    updateSelectInput(
      session,
      "mndStart",
      choices = months,
      selected = if (isTRUE(current %in% months)) current else months[1]
    )
  })

  output$months_msg <- renderText({
    months <- start_months()
    if (length(months) == 0L) {
      "No valid start month for this farm and horizon. Try fewer months."
    } else {
      paste0(
        "Valid: ",
        months[1],
        " … ",
        months[length(months)],
        " (",
        length(months),
        " months)"
      )
    }
  })

  # ── Run simulation ────────────────────────────────────────────────────────

  observeEvent(input$run, {
    req(rv$meta)
    rv$run_msg <- "Running…"
    rv$results <- NULL

    if (identical(rv$mode, "direct")) {
      farms_df <- tryCatch(
        {
          model <- optilok::new_model(
            rv$sim_data,
            disease = input$disease,
            contact_mode = input$contact_mode
          )
          model$run_simulation(
            lokStart = input$lokStart,
            mndStart = input$mndStart,
            predMnder = as.integer(input$predMnder),
            innenKm = if (input$nbr_type == "km") input$innenKm else NA,
            PO = if (input$nbr_type == "po") as.integer(input$PO) else NA,
            antallTestes = as.integer(input$antallTestes),
            tidTilUtslaktet = as.integer(input$tidTilUtslaktet),
            sims = as.integer(input$sims)
          )
          mat <- model$simulations$output_matrix_farms
          df <- as.data.frame(mat, stringsAsFactors = FALSE)
          df$farm_id <- rownames(mat)
          df$lok_nr <- strip_gen(df$farm_id)
          df
        },
        error = function(e) {
          rv$run_msg <- paste("Error:", conditionMessage(e))
          NULL
        }
      )
      if (is.null(farms_df)) {
        return()
      }
    } else {
      body <- list(
        lokStart = input$lokStart,
        mndStart = input$mndStart,
        predMnder = as.integer(input$predMnder),
        antallTestes = as.integer(input$antallTestes),
        tidTilUtslaktet = as.integer(input$tidTilUtslaktet),
        sims = as.integer(input$sims),
        disease = input$disease,
        contact_mode = input$contact_mode
      )
      if (input$nbr_type == "km") {
        body$innenKm <- input$innenKm
      } else {
        body$PO <- as.integer(input$PO)
      }

      resp <- api_post(trimws(input$base_url), "/simulate", body)

      if (!is.null(resp$error)) {
        rv$run_msg <- paste("Error:", resp$error)
        return()
      }

      farms_df <- flatten_farms(resp)
    }

    if (!is.null(farms_df)) {
      rv$results <- merge(
        farms_df,
        rv$meta$locations,
        by = "lok_nr",
        all.x = TRUE
      )
      # Highlight the farm this run started from, not whatever is selected now.
      rv$run_lokStart <- input$lokStart
    }
    rv$run_msg <- "Done."
  })

  # ── Base map ──────────────────────────────────────────────────────────────

  output$map <- renderLeaflet({
    m <- leaflet() |>
      addProviderTiles("Esri.WorldGrayCanvas") |>
      setView(lng = 5.3, lat = 60.8, zoom = 8)
    for (z in po_zones) {
      m <- addPolygons(
        m,
        lng = z$lng,
        lat = z$lat,
        label = z$label,
        color = "#2c3e50",
        weight = 1.5,
        fillOpacity = 0.03
      )
    }
    m
  })

  # ── Results table: all farms, highest risk first at the chosen horizon ────

  output$farms_table <- renderDT({
    df <- rv$results
    req(df)
    horizon <- input$horizon
    df <- df[order(df[[horizon]], decreasing = TRUE), , drop = FALSE]
    start <- strip_gen(df$farm_id) == strip_gen(rv$run_lokStart)

    tbl <- data.frame(
      Farm = df$lok_nr,
      Generation = df$farm_id,
      `3 mo (%)` = df$inf_3_months,
      `6 mo (%)` = df$inf_6_months,
      `12 mo (%)` = df$inf_12_months,
      `24 mo (%)` = df$inf_24_months,
      Lat = df$lat,
      Lon = df$lon,
      Start = ifelse(start, "yes", "no"),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )

    datatable(
      tbl,
      rownames = FALSE,
      selection = "none",
      options = list(
        pageLength = 20,
        order = list(), # keep the horizon order set above
        columnDefs = list(list(visible = FALSE, targets = ncol(tbl) - 1L))
      )
    ) |>
      formatRound(c("3 mo (%)", "6 mo (%)", "12 mo (%)", "24 mo (%)"), 1) |>
      formatRound(c("Lat", "Lon"), 4) |>
      formatStyle(
        "Start",
        target = "row",
        fontWeight = styleEqual("yes", "bold"),
        backgroundColor = styleEqual("yes", "#fdecea")
      )
  })

  # ── Update markers when results or horizon change ─────────────────────────

  observe({
    df <- rv$results
    horizon <- input$horizon
    lok <- rv$run_lokStart

    proxy <- leafletProxy("map", session)
    proxy |> clearMarkers() |> clearControls()

    if (is.null(df)) {
      return()
    }

    df <- df[!is.na(df$lat), ]
    if (nrow(df) == 0) {
      return()
    }

    pal <- colorNumeric("YlOrRd", domain = c(0, 100), na.color = "#aaaaaa")

    is_start <- strip_gen(df$farm_id) == strip_gen(lok)

    make_popup <- function(rows) {
      sprintf(
        "<b>%s</b><br/>3 mo: %.1f%%<br/>6 mo: %.1f%%<br/>12 mo: %.1f%%<br/>24 mo: %.1f%%",
        rows$farm_id,
        rows$inf_3_months,
        rows$inf_6_months,
        rows$inf_12_months,
        rows$inf_24_months
      )
    }

    others <- df[!is_start, , drop = FALSE]
    starters <- df[is_start, , drop = FALSE]

    if (nrow(others) > 0) {
      proxy |>
        addCircleMarkers(
          data = others,
          lat = ~lat,
          lng = ~lon,
          radius = 10,
          color = "#555555",
          weight = 1,
          fillColor = pal(others[[horizon]]),
          fillOpacity = 0.85,
          popup = make_popup(others)
        )
    }

    if (nrow(starters) > 0) {
      proxy |>
        addCircleMarkers(
          data = starters,
          lat = ~lat,
          lng = ~lon,
          radius = 13,
          color = "#c0392b",
          weight = 2,
          fillColor = "#e74c3c",
          fillOpacity = 0.95,
          popup = make_popup(starters)
        )
    }

    proxy |>
      addLegend(
        position = "bottomright",
        pal = pal,
        values = c(0, 100),
        title = "Infection probability (%)",
        opacity = 0.85
      )
  })
}

shinyApp(ui, server)
