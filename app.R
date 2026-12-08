# Read in data
thintin_site_a <- read.csv("thintin_site_A.csv")
thintin_site_b <- read.csv("thintin_site_B.csv")

library(shiny)
library(dplyr)
library(ggplot2)
library(plotly)
library(DT)
library(nortest)

# =====================================================
# PROVIDED FUNCTIONS
# =====================================================

flag_points <- function(values,
                        run_threshold = 70,
                        run_length = 3,
                        single_threshold = 140) {

  if (!is.numeric(values))
    stop("`values` must be a numeric vector.")

  if (anyNA(values))
    stop("`values` contains missing values")

  above <- values > run_threshold

  runs <- rle(above)

  in_long_run <- rep(
    runs$values & runs$lengths >= run_length,
    runs$lengths
  )

  in_long_run | values > single_threshold
}

ad_pvalue <- function(values) {
  nortest::ad.test(values)$p.value
}

# =====================================================
# UI
# =====================================================

ui <- fluidPage(

  tags$head(

    tags$title(
      "Residue Explorer - ThinTin Toy Traders"
    ),

    tags$link(
      rel = "stylesheet",
      href = "https://fonts.googleapis.com/css2?family=Nunito:wght@400;600;700&display=swap"
    ),

    tags$style(HTML("

    body {
      background-color: #FFF8EE;
      color: #2F7F7B;
      font-family: 'Nunito', sans-serif;
    }

    .well {
      background-color: #E8A0B4;
      border-color: #E8A0B4;
      color: white;
    }

    h1, h2, h3, h4 {
      color: #2F7F7B;
    }

    .btn {
      background-color: #F2B705;
      border-color: #F2B705;
      color: #2F7F7B;
      font-weight: bold;
    }

    .btn:hover {
      background-color: #dca603;
      border-color: #dca603;
      color: #2F7F7B;
    }

  "))
  ),

  titlePanel("Residue Explorer"),

  sidebarLayout(

    sidebarPanel(

      fileInput(
        "file",
        "Upload CSV File",
        accept = ".csv"
      ),

      selectInput(
        "product",
        "Select Product",
        choices = NULL
      ),

      dateRangeInput(
        "date_range",
        "Date Range"
      ),

      tags$hr(),

      h4("Investigation Parameters"),

      numericInput(
        "run_threshold",
        "Run Threshold",
        value = 70,
        min = 0
      ),

      numericInput(
        "run_length",
        "Run Length",
        value = 3,
        min = 1
      ),

      numericInput(
        "single_threshold",
        "Single Threshold",
        value = 140,
        min = 0
      ),

      tags$hr(),

      downloadButton(
        "download_ts",
        "Download Time Series Plot"
      ),

      br(),
      br(),

      downloadButton(
        "download_density",
        "Download Density Plot"
      )

    ),

    mainPanel(

      tabsetPanel(

        tabPanel(

          "Time Series",

          br(),

          plotlyOutput("timeseries_plot"),

        ),

        tabPanel(

          "Investigations",

          br(),

          uiOutput("investigation_explanation"),

          br(),

          actionButton(
            "toggle_remove",
            "Toggle Keep / Remove"
          ),

          br(),
          br(),

          DTOutput("investigation_table")

        ),

        tabPanel(

          "Distribution",

          br(),

          fluidRow(

            column(
              4,
              h3("Zero Count"),
              textOutput("zero_count")
            ),

            column(
              4,
              h3("AD p-value"),
              textOutput("ad_pvalue")
            )

          ),

          br(),

          plotOutput("density_plot")

        ),

        tabPanel(

          "Summary",

          br(),

          tableOutput("summary_table")

        )

      )

    )

  )

)

# =====================================================
# SERVER
# =====================================================

server <- function(input, output, session) {

  # ---------------------------------------------
  # Read uploaded data
  # ---------------------------------------------

  raw_data <- reactive({

    req(input$file)

    df <- read.csv(
      input$file$datapath,
      stringsAsFactors = FALSE
    )

    df$row_id <- seq_len(nrow(df))

    df$date <- as.Date(df$date)

    df

  })

  # ---------------------------------------------
  # Populate product selector
  # ---------------------------------------------

  observe({

    req(raw_data())

    products <- setdiff(
      names(raw_data()),
      c("date", "row_id")
    )

    updateSelectInput(
      session,
      "product",
      choices = products,
      selected = products[1]
    )

  })

  # ---------------------------------------------
  # Update date range
  # ---------------------------------------------

  observe({

    req(raw_data(), input$product)

    product_dates <- raw_data() %>%
      filter(!is.na(.data[[input$product]]))

    updateDateRangeInput(
      session,
      "date_range",
      start = min(product_dates$date),
      end = max(product_dates$date),
      min = min(product_dates$date),
      max = max(product_dates$date)
    )

  })

  # ---------------------------------------------
  # Product dataset
  # ---------------------------------------------

  product_data <- reactive({

    req(
      raw_data(),
      input$product
    )

    df <- raw_data()

    df <- df %>%
      transmute(
        row_id,
        date,
        value = .data[[input$product]]
      )

    df <- df %>%
      filter(!is.na(value))

    df <- df %>%
      filter(
        date >= input$date_range[1],
        date <= input$date_range[2]
      )

    df

  })

  # ---------------------------------------------
  # Remove Points
  # ---------------------------------------------

  removed_points <- reactiveVal(
    data.frame(
      row_id = numeric(),
      stringsAsFactors = FALSE
    )
  )

  # ---------------------------------------------
  # Flag investigations
  # ---------------------------------------------

  analysed_data <- reactive({

    req(product_data())

    df <- product_data()

    df$investigate <- flag_points(

      values = df$value,

      run_threshold = input$run_threshold,

      run_length = input$run_length,

      single_threshold = input$single_threshold

    )

    df$Reason <- NA_character_

    df$Reason[
      df$investigate &
        df$value > input$single_threshold
    ] <- paste0(
      "Value exceeds single threshold (",
      input$single_threshold,
      ")"
    )

    df$Reason[
      df$investigate &
        is.na(df$Reason)
    ] <- paste0(
      "Part of a run of ",
      input$run_length,
      " or more consecutive values above ",
      input$run_threshold
    )

    df

  })

  # ---------------------------------------------
  # Investigation Explanation
  # ---------------------------------------------

  output$investigation_explanation <- renderUI({

    div(

      style = "
      background-color:#FFF8EE;
      border:2px solid #2F7F7B;
      border-radius:5px;
      padding:15px;
      margin-bottom:10px;
    ",

      HTML(
        paste0(
          "<b>How points are selected for investigation</b><br><br>",
          "A point will be flagged if either:<br>",
          "<ul>",
          "<li>The value exceeds the Single Threshold of <b>",
          input$single_threshold,
          "</b>.</li>",
          "<li>It forms part of a sequence of ",
          input$run_length,
          " or more consecutive values above the Run Threshold of <b>",
          input$run_threshold,
          "</b>.</li>",
          "</ul>",
          "<b>",
          sum(analysed_data()$investigate),
          "</b> point(s) are currently flagged for investigation.<br><br>",

          "Select one or more rows in the table below and click ",
          "<b>Toggle Keep / Remove</b> ",
          "to decide whether those observations should remain in the dataset."
        )
      )

    )

  })

  # ---------------------------------------------
  # Time series plot
  # ---------------------------------------------

  output$timeseries_plot <- renderPlotly({

    req(analysed_data())

    p <- ggplot(
      analysed_data(),
      aes(
        x = date,
        y = value,
        colour = investigate,
        shape = investigate,
        text = paste(
          "Date:", date,
          "<br>Value:", value,
          "<br>Row:", row_id
        )
      )
    ) +
      geom_line(colour = "grey60") +
      geom_point(size = 3) +
      scale_colour_manual(
        values = c(
          "FALSE" = "#2F7F7B",
          "TRUE" = "#D1495B"
        )
      ) +
      scale_shape_manual(
        values = c(
          "FALSE" = 16,
          "TRUE" = 17
        )
      ) +
      theme_minimal()

    ggplotly(
      p,
      tooltip = "text",
      source = "ts"
    )

  })

  # ---------------------------------------------
  # Download Time Series Plot
  # ---------------------------------------------

  output$download_ts <- downloadHandler(

    filename = function() {
      paste0(
        input$product,
        "_timeseries.png"
      )
    },

    content = function(file) {

      p <- ggplot(

        analysed_data(),

        aes(
          x = date,
          y = value,
          colour = investigate,
          shape = investigate
        )

      ) +

        geom_line(colour = "grey60") +

        geom_point(size = 3) +

        scale_colour_manual(
          values = c(
            "FALSE" = "#2F7F7B",
            "TRUE" = "#D1495B"
          )
        ) +

        scale_shape_manual(
          values = c(
            "FALSE" = 16,
            "TRUE" = 17
          )
        ) +

        theme_minimal() +

        labs(
          title = paste(
            "Time Series -",
            input$product
          ),
          x = "Date",
          y = "Residue"
        )

      ggsave(
        file,
        plot = p,
        width = 8,
        height = 5,
        dpi = 300
      )

    }

  )

  # ---------------------------------------------
  # Investigation table
  # ---------------------------------------------

  output$investigation_table <- renderDT({

    df <- analysed_data() %>%
      filter(investigate)

    df$Decision <- ifelse(
      df$row_id %in% removed_points()$row_id,
      "Remove",
      "Keep"
    )

    datatable(

      df[, c(
        "row_id",
        "date",
        "value",
        "Reason",
        "Decision"
      )],

      colnames = c(

        "Record ID",
        "Date",
        "Value",
        "Reason",
        "Decision"

      ),

      selection = "multiple",

      options = list(

        pageLength = 10

      )

    )

  })

  # ---------------------------------------------
  # Toggle remove/keep
  # ---------------------------------------------

  observeEvent(
    input$toggle_remove,
    {

      selected_rows <-
        input$investigation_table_rows_selected

      req(length(selected_rows) > 0)

      investigation_df <- analysed_data() %>%
        filter(investigate)

      selected_ids <-
        investigation_df$row_id[selected_rows]

      current_removed <-
        removed_points()$row_id

      for(id in selected_ids){

        if(id %in% current_removed){

          current_removed <-
            setdiff(current_removed, id)

        } else {

          current_removed <-
            c(current_removed, id)

        }

      }

      removed_points(
        data.frame(
          row_id = current_removed
        )
      )

    }
  )

  # ---------------------------------------------
  # Zero count
  # ---------------------------------------------

  output$zero_count <- renderText({

    sum(
      analysed_data()$value == 0
    )

  })

  # ---------------------------------------------
  # AD p-value
  # ---------------------------------------------

  output$ad_pvalue <- renderText({

    pos_values <- analysed_data()$value[
      analysed_data()$value > 0
    ]

    if(length(pos_values) < 5)
      return("Not enough data")

    round(
      ad_pvalue(pos_values),
      4
    )

  })

  # ---------------------------------------------
  # Density plot
  # ---------------------------------------------

  output$density_plot <- renderPlot({

    pos_values <- analysed_data()$value[
      analysed_data()$value > 0
    ]

    validate(
      need(
        length(pos_values) > 1,
        "Not enough positive values."
      )
    )

    ggplot(
      data.frame(value = pos_values),
      aes(x = value)
    ) +
      geom_density(
        fill = "steelblue",
        alpha = 0.4
      ) +
      theme_minimal() +
      labs(
        x = "Residue",
        y = "Density"
      )

  })

  # ---------------------------------------------
  # Download Density Plot
  # ---------------------------------------------

  output$download_density <- downloadHandler(

    filename = function() {
      paste0(
        input$product,
        "_density.png"
      )
    },

    content = function(file) {

      pos_values <- analysed_data()$value[
        analysed_data()$value > 0
      ]

      p <- ggplot(
        data.frame(value = pos_values),
        aes(x = value)
      ) +

        geom_density(
          fill = "steelblue",
          alpha = 0.4
        ) +

        theme_minimal() +

        labs(
          title = paste(
            "Distribution -",
            input$product
          ),
          x = "Residue",
          y = "Density"
        )

      ggsave(
        file,
        plot = p,
        width = 8,
        height = 5,
        dpi = 300
      )

    }

  )

  # ---------------------------------------------
  # Summary table
  # ---------------------------------------------

  output$summary_table <- renderTable({

    df <- analysed_data()

    data.frame(

      Metric = c(
        "Product",
        "Records",
        "Zero Results",
        "Investigations"
      ),

      Value = c(
        input$product,
        nrow(df),
        sum(df$value == 0),
        sum(df$investigate)
      )

    )

  })

}

# =====================================================
# RUN APP
# =====================================================

shinyApp(ui, server)

library(shiny)
runGitHub(repo = "masters_mm961", username = "ethanpollitt1")

##
