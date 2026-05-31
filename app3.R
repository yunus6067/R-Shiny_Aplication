# ============================================================
# Shiny App: Transformations of Continuous Random Variables
# Includes:
#   1. One-dimensional transformations: Y = g(X)
#   2. Two-dimensional transformations: Z = h(X, Y)
#
# Required packages:
# install.packages(c("shiny", "bslib", "ggplot2", "dplyr", "MASS", "DT"))
# ============================================================

library(shiny)
library(bslib)
library(ggplot2)
library(dplyr)
library(MASS)
library(DT)

# ============================================================
# COMMON HELPER FUNCTIONS
# ============================================================

# ------------------------------------------------------------
# Density function for a selected continuous distribution
# ------------------------------------------------------------

density_continuous <- function(x, params) {
  if (params$dist == "normal") {
    return(dnorm(x, mean = params$mu, sd = params$sigma))
  }
  
  if (params$dist == "exponential") {
    return(dexp(x, rate = params$lambda))
  }
  
  if (params$dist == "uniform") {
    return(dunif(x, min = params$a, max = params$b))
  }
  
  if (params$dist == "gamma") {
    return(dgamma(x, shape = params$alpha, scale = params$theta))
  }
  
  rep(NA_real_, length(x))
}

# ------------------------------------------------------------
# Generate sample from a selected continuous distribution
# ------------------------------------------------------------

generate_continuous_sample <- function(n, params) {
  if (params$dist == "normal") {
    return(rnorm(n, mean = params$mu, sd = params$sigma))
  }
  
  if (params$dist == "exponential") {
    return(rexp(n, rate = params$lambda))
  }
  
  if (params$dist == "uniform") {
    return(runif(n, min = params$a, max = params$b))
  }
  
  if (params$dist == "gamma") {
    return(rgamma(n, shape = params$alpha, scale = params$theta))
  }
  
  numeric(0)
}

# ------------------------------------------------------------
# Probability that X > 0
# Used for log(X), because log is defined only for X > 0.
# ------------------------------------------------------------

prob_positive <- function(params) {
  if (params$dist == "normal") {
    return(1 - pnorm(0, mean = params$mu, sd = params$sigma))
  }
  
  if (params$dist == "exponential") {
    return(1)
  }
  
  if (params$dist == "gamma") {
    return(1)
  }
  
  if (params$dist == "uniform") {
    if (params$b <= 0) {
      return(0)
    }
    
    if (params$a >= 0) {
      return(1)
    }
    
    return(params$b / (params$b - params$a))
  }
  
  NA_real_
}

# ------------------------------------------------------------
# Descriptive statistics for one variable
# ------------------------------------------------------------

summary_statistics <- function(values) {
  values <- values[is.finite(values)]
  
  if (length(values) == 0) {
    return(data.frame(
      Indicator = "No valid values",
      Value = NA
    ))
  }
  
  q <- quantile(values, probs = c(0.25, 0.50, 0.75), names = FALSE)
  
  variance_value <- ifelse(length(values) >= 2, var(values), NA)
  sd_value <- ifelse(length(values) >= 2, sd(values), NA)
  
  data.frame(
    Indicator = c(
      "Sample size",
      "Mean",
      "Empirical variance",
      "Empirical standard deviation",
      "Minimum",
      "First quartile Q1",
      "Median Q2",
      "Third quartile Q3",
      "Maximum"
    ),
    Value = round(c(
      length(values),
      mean(values),
      variance_value,
      sd_value,
      min(values),
      q[1],
      q[2],
      q[3],
      max(values)
    ), 6)
  )
}

# ------------------------------------------------------------
# Compact statistics for X, Y, Z in the 2D component
# ------------------------------------------------------------

summary_statistics_2d <- function(x, y, z) {
  data.frame(
    Variable = c("X", "Y", "Z = h(X,Y)"),
    Mean = round(c(mean(x), mean(y), mean(z)), 6),
    Variance = round(c(var(x), var(y), var(z)), 6),
    Standard_deviation = round(c(sd(x), sd(y), sd(z)), 6),
    Minimum = round(c(min(x), min(y), min(z)), 6),
    Maximum = round(c(max(x), max(y), max(z)), 6)
  )
}

# ------------------------------------------------------------
# Empirical skewness, used for automatic interpretation
# ------------------------------------------------------------

empirical_skewness <- function(values) {
  values <- values[is.finite(values)]
  
  if (length(values) < 3) {
    return(NA_real_)
  }
  
  s <- sd(values)
  
  if (s == 0) {
    return(NA_real_)
  }
  
  mean(((values - mean(values)) / s)^3)
}

# ------------------------------------------------------------
# Create theoretical density curve data
# ------------------------------------------------------------

create_density_curve <- function(values, density_function, label_name) {
  values <- values[is.finite(values)]
  
  if (length(values) < 2) {
    return(data.frame(
      value = numeric(0),
      density = numeric(0),
      variable = character(0)
    ))
  }
  
  min_value <- min(values)
  max_value <- max(values)
  
  if (min_value == max_value) {
    min_value <- min_value - 1
    max_value <- max_value + 1
  }
  
  range_width <- max_value - min_value
  padding <- 0.05 * range_width
  
  grid <- seq(
    from = min_value - padding,
    to = max_value + padding,
    length.out = 600
  )
  
  density_values <- density_function(grid)
  density_values[!is.finite(density_values)] <- NA_real_
  
  data.frame(
    value = grid,
    density = density_values,
    variable = label_name
  )
}

# ============================================================
# ONE-DIMENSIONAL TRANSFORMATION FUNCTIONS
# ============================================================

# ------------------------------------------------------------
# Density function for Y = g(X)
# ------------------------------------------------------------

density_transformed_1d <- function(y, params, transformation) {
  fx <- function(z) density_continuous(z, params)
  
  result <- rep(0, length(y))
  
  # Y = X^2
  if (transformation == "square") {
    valid <- y > 0
    sqrt_y <- sqrt(y[valid])
    result[valid] <- (fx(sqrt_y) + fx(-sqrt_y)) / (2 * sqrt_y)
    result[!is.finite(result)] <- NA_real_
    return(result)
  }
  
  # Y = |X|
  if (transformation == "abs") {
    valid <- y >= 0
    result[valid] <- fx(y[valid]) + fx(-y[valid])
    result[!is.finite(result)] <- NA_real_
    return(result)
  }
  
  # Y = log(X), X > 0
  if (transformation == "log") {
    p_pos <- prob_positive(params)
    
    if (is.na(p_pos) || p_pos <= 0) {
      return(result)
    }
    
    exp_y <- exp(y)
    result <- fx(exp_y) * exp_y / p_pos
    result[!is.finite(result)] <- NA_real_
    return(result)
  }
  
  # Y = exp(X), Y > 0
  if (transformation == "exp") {
    valid <- y > 0
    result[valid] <- fx(log(y[valid])) / y[valid]
    result[!is.finite(result)] <- NA_real_
    return(result)
  }
  
  # Y = sigmoid(X), 0 < Y < 1
  if (transformation == "sigmoid") {
    valid <- y > 0 & y < 1
    logit_y <- log(y[valid] / (1 - y[valid]))
    result[valid] <- fx(logit_y) / (y[valid] * (1 - y[valid]))
    result[!is.finite(result)] <- NA_real_
    return(result)
  }
  
  result
}

# ------------------------------------------------------------
# Apply one-dimensional transformation Y = g(X)
# ------------------------------------------------------------

apply_transformation_1d <- function(x, transformation) {
  invalid_count <- 0
  warning_message <- NULL
  
  if (transformation == "square") {
    y_raw <- x^2
    valid <- is.finite(y_raw)
    invalid_count <- sum(!valid)
    
    if (invalid_count > 0) {
      warning_message <- paste(
        invalid_count,
        "values were removed because x^2 produced non-finite values."
      )
    }
    
    return(list(y = y_raw[valid], invalid_count = invalid_count, warning_message = warning_message))
  }
  
  if (transformation == "abs") {
    y_raw <- abs(x)
    valid <- is.finite(y_raw)
    invalid_count <- sum(!valid)
    
    if (invalid_count > 0) {
      warning_message <- paste(
        invalid_count,
        "values were removed because |x| produced non-finite values."
      )
    }
    
    return(list(y = y_raw[valid], invalid_count = invalid_count, warning_message = warning_message))
  }
  
  if (transformation == "log") {
    valid <- is.finite(x) & x > 0
    invalid_count <- sum(!valid)
    
    if (invalid_count > 0) {
      warning_message <- paste(
        invalid_count,
        "values were removed because log(x) is defined only for x > 0."
      )
    }
    
    return(list(y = log(x[valid]), invalid_count = invalid_count, warning_message = warning_message))
  }
  
  if (transformation == "exp") {
    y_raw <- exp(x)
    valid <- is.finite(y_raw)
    invalid_count <- sum(!valid)
    
    if (invalid_count > 0) {
      warning_message <- paste(
        invalid_count,
        "values were removed because exp(x) produced very large non-finite values."
      )
    }
    
    return(list(y = y_raw[valid], invalid_count = invalid_count, warning_message = warning_message))
  }
  
  if (transformation == "sigmoid") {
    y_raw <- plogis(x)
    valid <- is.finite(y_raw)
    invalid_count <- sum(!valid)
    
    if (invalid_count > 0) {
      warning_message <- paste(
        invalid_count,
        "values were removed because the sigmoid transformation produced non-finite values."
      )
    }
    
    return(list(y = y_raw[valid], invalid_count = invalid_count, warning_message = warning_message))
  }
  
  list(y = numeric(0), invalid_count = length(x), warning_message = "Unknown transformation.")
}

# ------------------------------------------------------------
# Automatic interpretation for one-dimensional transformations
# ------------------------------------------------------------

automatic_interpretation_1d <- function(x, y, transformation) {
  messages <- character(0)
  
  if (length(y) == 0) {
    return("The transformation did not produce valid Y values.")
  }
  
  skew_x <- empirical_skewness(x)
  skew_y <- empirical_skewness(y)
  
  if (is.finite(skew_x) && is.finite(skew_y)) {
    if (abs(skew_y - skew_x) > 0.5) {
      messages <- c(messages, "The transformation changed the symmetry/asymmetry of the distribution.")
    }
  }
  
  if (min(y, na.rm = TRUE) > 0) {
    messages <- c(messages, "The transformed variable produced strictly positive values.")
  }
  
  if (transformation == "square") {
    messages <- c(
      messages,
      "The transformation g(x) = x^2 produces non-negative values.",
      "Large absolute values of X become even larger after squaring, so extreme values are accentuated.",
      "If X follows N(0, 1), then Y = X^2 is related to the chi-square distribution with one degree of freedom."
    )
  }
  
  if (transformation == "abs") {
    messages <- c(
      messages,
      "The transformation g(x) = |x| folds negative values onto the positive axis.",
      "The transformed variable is non-negative.",
      "This transformation removes the sign information from the original variable."
    )
  }
  
  if (transformation == "log") {
    messages <- c(
      messages,
      "The transformation g(x) = log(x) is defined only for x > 0.",
      "Non-positive values of X are removed before applying the transformation.",
      "The logarithm compresses large positive values and can reduce right skewness."
    )
  }
  
  if (transformation == "exp") {
    messages <- c(
      messages,
      "The transformation g(x) = exp(x) produces strictly positive values.",
      "The exponential transformation accentuates large values.",
      "Small differences in large X values can become very large differences in Y values."
    )
  }
  
  if (transformation == "sigmoid") {
    messages <- c(
      messages,
      "The sigmoid transformation maps all values into the interval (0, 1).",
      "Very large positive values are compressed close to 1.",
      "Very large negative values are compressed close to 0.",
      "This transformation strongly compresses extreme values."
    )
  }
  
  unique(messages)
}

# ============================================================
# TWO-DIMENSIONAL TRANSFORMATION FUNCTIONS
# ============================================================

# ------------------------------------------------------------
# Apply two-dimensional transformation Z = h(X,Y)
# ------------------------------------------------------------

apply_transformation_2d <- function(x, y, transformation) {
  if (transformation == "sum") {
    return(x + y)
  }
  
  if (transformation == "difference") {
    return(x - y)
  }
  
  if (transformation == "product") {
    return(x * y)
  }
  
  if (transformation == "radius") {
    return(sqrt(x^2 + y^2))
  }
  
  rep(NA_real_, length(x))
}

# ------------------------------------------------------------
# Generate bivariate normal sample
# ------------------------------------------------------------

generate_bivariate_normal <- function(n, mu_x, mu_y, sigma_x, sigma_y, rho) {
  covariance_xy <- rho * sigma_x * sigma_y
  
  sigma_matrix <- matrix(
    c(
      sigma_x^2, covariance_xy,
      covariance_xy, sigma_y^2
    ),
    nrow = 2,
    byrow = TRUE
  )
  
  sample_matrix <- MASS::mvrnorm(
    n = n,
    mu = c(mu_x, mu_y),
    Sigma = sigma_matrix
  )
  
  data.frame(
    X = sample_matrix[, 1],
    Y = sample_matrix[, 2]
  )
}

# ------------------------------------------------------------
# Automatic interpretation for two-dimensional simulations
# ------------------------------------------------------------

automatic_interpretation_2d <- function(x, y, z, generation_mode, transformation) {
  messages <- character(0)
  
  empirical_rho <- cor(x, y)
  
  if (generation_mode == "independent") {
    messages <- c(
      messages,
      "X and Y were generated independently. The empirical correlation should usually be close to 0, especially for large sample sizes."
    )
  }
  
  if (generation_mode == "bivariate_normal") {
    messages <- c(
      messages,
      "X and Y were generated from a bivariate normal distribution. The scatterplot should show the effect of the selected correlation parameter rho."
    )
  }
  
  if (is.finite(empirical_rho)) {
    if (empirical_rho > 0.3) {
      messages <- c(messages, "The empirical correlation is positive: large values of X tend to appear together with large values of Y.")
    } else if (empirical_rho < -0.3) {
      messages <- c(messages, "The empirical correlation is negative: large values of X tend to appear together with small values of Y.")
    } else {
      messages <- c(messages, "The empirical correlation is close to zero: there is no strong linear relationship between X and Y.")
    }
  }
  
  if (transformation == "sum") {
    messages <- c(messages, "The transformation h(X,Y) = X + Y combines the two variables by addition.")
  }
  
  if (transformation == "difference") {
    messages <- c(messages, "The transformation h(X,Y) = X - Y measures the difference between the two variables.")
  }
  
  if (transformation == "product") {
    messages <- c(messages, "The transformation h(X,Y) = X * Y can accentuate extreme values when both variables have large absolute values.")
  }
  
  if (transformation == "radius") {
    messages <- c(messages, "The transformation h(X,Y) = sqrt(X^2 + Y^2) represents the distance from the origin and always produces non-negative values.")
  }
  
  unique(messages)
}

# ============================================================
# USER INTERFACE
# ============================================================

ui <- navbarPage(
  title = "Transformations of Random Variables",
  theme = bs_theme(
    version = 5,
    bootswatch = "flatly",
    primary = "#2C3E50"
  ),
  
  # ==========================================================
  # TAB 1: ONE-DIMENSIONAL COMPONENT
  # ==========================================================
  
  tabPanel(
    "1D transformation: Y = g(X)",
    
    sidebarLayout(
      sidebarPanel(
        h4("1. Distribution of X"),
        
        selectInput(
          inputId = "dist1",
          label = "Choose the distribution of X:",
          choices = c(
            "Normal N(mu, sigma^2)" = "normal",
            "Exponential Exp(lambda)" = "exponential",
            "Uniform Unif(a, b)" = "uniform",
            "Gamma Gamma(alpha, theta)" = "gamma"
          ),
          selected = "normal"
        ),
        
        conditionalPanel(
          condition = "input.dist1 == 'normal'",
          numericInput("mu1", "Mean mu:", value = 0),
          numericInput("sigma1", "Standard deviation sigma:", value = 1, min = 0.0001)
        ),
        
        conditionalPanel(
          condition = "input.dist1 == 'exponential'",
          numericInput("lambda1", "Rate lambda:", value = 1, min = 0.0001)
        ),
        
        conditionalPanel(
          condition = "input.dist1 == 'uniform'",
          numericInput("a1", "Lower limit a:", value = -2),
          numericInput("b1", "Upper limit b:", value = 2)
        ),
        
        conditionalPanel(
          condition = "input.dist1 == 'gamma'",
          numericInput("alpha1", "Shape alpha:", value = 2, min = 0.0001),
          numericInput("theta1", "Scale theta:", value = 1, min = 0.0001)
        ),
        
        hr(),
        
        h4("2. Sample settings"),
        
        numericInput(
          inputId = "n1",
          label = "Sample size n:",
          value = 1000,
          min = 10,
          max = 100000,
          step = 100
        ),
        
        numericInput(
          inputId = "seed1",
          label = "Random seed:",
          value = 123,
          min = 1,
          step = 1
        ),
        
        sliderInput(
          inputId = "bins1",
          label = "Number of histogram bins:",
          min = 10,
          max = 100,
          value = 30
        ),
        
        hr(),
        
        h4("3. Transformation"),
        
        selectInput(
          inputId = "transformation1",
          label = "Choose transformation g:",
          choices = c(
            "g(x) = x^2" = "square",
            "g(x) = |x|" = "abs",
            "g(x) = log(x)" = "log",
            "g(x) = exp(x)" = "exp",
            "g(x) = 1 / (1 + exp(-x))" = "sigmoid"
          ),
          selected = "square"
        ),
        
        br(),
        
        actionButton(
          inputId = "generate1",
          label = "Generate 1D sample",
          class = "btn-primary"
        )
      ),
      
      mainPanel(
        tabsetPanel(
          tabPanel(
            "Summary",
            h3("1D simulation summary"),
            verbatimTextOutput("summary_text_1d"),
            br(),
            uiOutput("warning_text_1d")
          ),
          
          tabPanel(
            "Statistics",
            h3("Numerical indicators for X"),
            DTOutput("stats_x_1d"),
            br(),
            h3("Numerical indicators for Y = g(X)"),
            DTOutput("stats_y_1d")
          ),
          
          tabPanel(
            "Histogram of X",
            h3("Histogram of X with theoretical density"),
            plotOutput("plot_x_1d", height = "500px")
          ),
          
          tabPanel(
            "Histogram of Y",
            h3("Histogram of Y with theoretical density"),
            plotOutput("plot_y_1d", height = "500px")
          ),
          
          tabPanel(
            "Comparison",
            h3("Comparative histograms of X and Y"),
            plotOutput("plot_comparison_1d", height = "600px")
          ),
          
          tabPanel(
            "Interpretation",
            h3("Automatic interpretation"),
            uiOutput("interpretation_1d")
          ),
          
          tabPanel(
            "Theory",
            h3("Theoretical notes"),
            
            h4("1. Transformation Y = X²"),
            p("If X follows a standard normal distribution N(0, 1), then Y = X² follows a chi-square distribution with one degree of freedom."),
            p("This transformation removes the sign of X and produces only non-negative values. Large absolute values become even larger after squaring."),
            
            h4("2. Transformation Y = log(X)"),
            p("The logarithm is defined only for positive values. If X can take negative or zero values, those observations cannot be transformed using log(X)."),
            p("The logarithm compresses large positive values and can reduce strong right skewness."),
            
            h4("3. Density verification"),
            p("The histogram is displayed using density scaling. A theoretical probability density curve is plotted over it. If the simulation is correct and the sample size is large, the histogram should approximately follow the theoretical curve.")
          )
        )
      )
    )
  ),
  
  # ==========================================================
  # TAB 2: TWO-DIMENSIONAL COMPONENT
  # ==========================================================
  
  tabPanel(
    "2D transformation: Z = h(X,Y)",
    
    sidebarLayout(
      sidebarPanel(
        h4("1. Generation mode"),
        
        radioButtons(
          inputId = "generation2",
          label = "Choose how to generate the pair (X, Y):",
          choices = c(
            "X and Y independent" = "independent",
            "Bivariate normal with correlation rho" = "bivariate_normal"
          ),
          selected = "independent"
        ),
        
        hr(),
        
        conditionalPanel(
          condition = "input.generation2 == 'independent'",
          
          h4("2. Distribution of X"),
          
          selectInput(
            inputId = "dist_x2",
            label = "Choose distribution of X:",
            choices = c(
              "Normal N(mu, sigma^2)" = "normal",
              "Exponential Exp(lambda)" = "exponential",
              "Uniform Unif(a, b)" = "uniform",
              "Gamma Gamma(alpha, theta)" = "gamma"
            ),
            selected = "normal"
          ),
          
          conditionalPanel(
            condition = "input.dist_x2 == 'normal'",
            numericInput("mu_x2", "X mean mu:", value = 0),
            numericInput("sigma_x2", "X standard deviation sigma:", value = 1, min = 0.0001)
          ),
          
          conditionalPanel(
            condition = "input.dist_x2 == 'exponential'",
            numericInput("lambda_x2", "X rate lambda:", value = 1, min = 0.0001)
          ),
          
          conditionalPanel(
            condition = "input.dist_x2 == 'uniform'",
            numericInput("a_x2", "X lower limit a:", value = -2),
            numericInput("b_x2", "X upper limit b:", value = 2)
          ),
          
          conditionalPanel(
            condition = "input.dist_x2 == 'gamma'",
            numericInput("alpha_x2", "X shape alpha:", value = 2, min = 0.0001),
            numericInput("theta_x2", "X scale theta:", value = 1, min = 0.0001)
          ),
          
          hr(),
          
          h4("3. Distribution of Y"),
          
          selectInput(
            inputId = "dist_y2",
            label = "Choose distribution of Y:",
            choices = c(
              "Normal N(mu, sigma^2)" = "normal",
              "Exponential Exp(lambda)" = "exponential",
              "Uniform Unif(a, b)" = "uniform",
              "Gamma Gamma(alpha, theta)" = "gamma"
            ),
            selected = "normal"
          ),
          
          conditionalPanel(
            condition = "input.dist_y2 == 'normal'",
            numericInput("mu_y2", "Y mean mu:", value = 0),
            numericInput("sigma_y2", "Y standard deviation sigma:", value = 1, min = 0.0001)
          ),
          
          conditionalPanel(
            condition = "input.dist_y2 == 'exponential'",
            numericInput("lambda_y2", "Y rate lambda:", value = 1, min = 0.0001)
          ),
          
          conditionalPanel(
            condition = "input.dist_y2 == 'uniform'",
            numericInput("a_y2", "Y lower limit a:", value = -2),
            numericInput("b_y2", "Y upper limit b:", value = 2)
          ),
          
          conditionalPanel(
            condition = "input.dist_y2 == 'gamma'",
            numericInput("alpha_y2", "Y shape alpha:", value = 2, min = 0.0001),
            numericInput("theta_y2", "Y scale theta:", value = 1, min = 0.0001)
          )
        ),
        
        conditionalPanel(
          condition = "input.generation2 == 'bivariate_normal'",
          
          h4("2. Bivariate normal parameters"),
          
          numericInput("mu_x_bvn2", "mu_X:", value = 0),
          numericInput("mu_y_bvn2", "mu_Y:", value = 0),
          numericInput("sigma_x_bvn2", "sigma_X:", value = 1, min = 0.0001),
          numericInput("sigma_y_bvn2", "sigma_Y:", value = 1, min = 0.0001),
          
          sliderInput(
            inputId = "rho_bvn2",
            label = "Correlation rho:",
            min = -0.99,
            max = 0.99,
            value = 0,
            step = 0.01
          )
        ),
        
        hr(),
        
        h4("4. Sample and transformation"),
        
        numericInput(
          inputId = "n2",
          label = "Sample size n:",
          value = 1000,
          min = 10,
          max = 100000,
          step = 100
        ),
        
        numericInput(
          inputId = "seed2",
          label = "Random seed:",
          value = 123,
          min = 1,
          step = 1
        ),
        
        sliderInput(
          inputId = "bins2",
          label = "Number of histogram bins:",
          min = 10,
          max = 100,
          value = 30
        ),
        
        selectInput(
          inputId = "transformation2",
          label = "Choose transformation h:",
          choices = c(
            "h(X,Y) = X + Y" = "sum",
            "h(X,Y) = X - Y" = "difference",
            "h(X,Y) = X * Y" = "product",
            "h(X,Y) = sqrt(X^2 + Y^2)" = "radius"
          ),
          selected = "sum"
        ),
        
        br(),
        
        actionButton(
          inputId = "generate2",
          label = "Generate 2D sample",
          class = "btn-primary"
        )
      ),
      
      mainPanel(
        tabsetPanel(
          tabPanel(
            "Summary",
            h3("2D simulation summary"),
            verbatimTextOutput("summary_text_2d"),
            br(),
            uiOutput("interpretation_2d")
          ),
          
          tabPanel(
            "Statistics",
            h3("Numerical indicators for X, Y, and Z"),
            DTOutput("stats_2d"),
            br(),
            h3("Covariance and correlation"),
            DTOutput("cov_cor_2d")
          ),
          
          tabPanel(
            "Scatterplot",
            h3("Scatterplot of generated pairs (Xᵢ, Yᵢ)"),
            plotOutput("scatter_2d", height = "550px")
          ),
          
          tabPanel(
            "Histograms",
            h3("Histograms of X, Y, and Z"),
            plotOutput("histograms_2d", height = "650px")
          ),
          
          tabPanel(
            "Histogram of Z",
            h3("Histogram of transformed variable Z = h(X,Y)"),
            plotOutput("hist_z_2d", height = "500px")
          ),
          
          tabPanel(
            "Rho comparison",
            h3("Visual comparison for rho = 0, rho = 0.5, rho = -0.5"),
            p("This section uses the bivariate normal model with the selected means and standard deviations. It shows how the scatterplot changes when rho changes."),
            plotOutput("rho_comparison_2d", height = "650px")
          ),
          
          tabPanel(
            "Theory",
            h3("Theoretical notes for the 2D component"),
            
            h4("1. Independent variables"),
            p("When X and Y are generated independently, knowing the value of X does not provide information about the value of Y. The empirical correlation should be close to 0 for large samples."),
            
            h4("2. Bivariate normal distribution"),
            p("For the bivariate normal case, X and Y are generated together using means mu_X, mu_Y, standard deviations sigma_X, sigma_Y, and correlation rho."),
            p("If rho is positive, large X values tend to appear with large Y values. If rho is negative, large X values tend to appear with small Y values. If rho is close to zero, the linear relationship is weak."),
            
            h4("3. Two-dimensional transformations"),
            p("The application implements h(X,Y) = X + Y, h(X,Y) = X - Y, h(X,Y) = X * Y, and h(X,Y) = sqrt(X^2 + Y^2)."),
            p("The last transformation represents the distance of the point (X,Y) from the origin and always produces non-negative values.")
          )
        )
      )
    )
  )
)

# ============================================================
# SERVER
# ============================================================

server <- function(input, output, session) {
  
  # ==========================================================
  # 1D SIMULATION
  # ==========================================================
  
  simulation_1d <- eventReactive(input$generate1, {
    params <- list(
      dist = input$dist1,
      mu = input$mu1,
      sigma = input$sigma1,
      lambda = input$lambda1,
      a = input$a1,
      b = input$b1,
      alpha = input$alpha1,
      theta = input$theta1
    )
    
    validate(
      need(input$n1 >= 10, "Sample size n must be at least 10."),
      need(input$n1 <= 100000, "Sample size n must not exceed 100000."),
      need(input$dist1 != "normal" || params$sigma > 0, "For the normal distribution, sigma must be strictly positive."),
      need(input$dist1 != "exponential" || params$lambda > 0, "For the exponential distribution, lambda must be strictly positive."),
      need(input$dist1 != "gamma" || params$alpha > 0, "For the gamma distribution, alpha must be strictly positive."),
      need(input$dist1 != "gamma" || params$theta > 0, "For the gamma distribution, theta must be strictly positive."),
      need(input$dist1 != "uniform" || params$b > params$a, "For the uniform distribution, b must be greater than a.")
    )
    
    set.seed(input$seed1)
    
    x <- generate_continuous_sample(as.integer(input$n1), params)
    
    transformed <- apply_transformation_1d(
      x = x,
      transformation = input$transformation1
    )
    
    list(
      params = params,
      x = x,
      y = transformed$y,
      invalid_count = transformed$invalid_count,
      warning_message = transformed$warning_message,
      transformation = input$transformation1
    )
  }, ignoreNULL = FALSE)
  
  output$summary_text_1d <- renderPrint({
    sim <- simulation_1d()
    
    cat("Selected distribution of X:", sim$params$dist, "\n")
    cat("Selected transformation:", sim$transformation, "\n")
    cat("Generated sample size for X:", length(sim$x), "\n")
    cat("Valid sample size for Y:", length(sim$y), "\n")
    cat("Invalid / removed values:", sim$invalid_count, "\n")
  })
  
  output$warning_text_1d <- renderUI({
    sim <- simulation_1d()
    
    if (is.null(sim$warning_message)) {
      return(div(style = "color: darkgreen;", strong("No invalid values were produced by the transformation.")))
    }
    
    div(style = "color: darkred;", strong("Warning: "), sim$warning_message)
  })
  
  output$stats_x_1d <- renderDT({
    sim <- simulation_1d()
    
    datatable(
      summary_statistics(sim$x),
      rownames = FALSE,
      options = list(
        pageLength = 10,
        dom = "t"
      )
    )
  })
  
  output$stats_y_1d <- renderDT({
    sim <- simulation_1d()
    
    datatable(
      summary_statistics(sim$y),
      rownames = FALSE,
      options = list(
        pageLength = 10,
        dom = "t"
      )
    )
  })
  
  output$plot_x_1d <- renderPlot({
    sim <- simulation_1d()
    
    x <- sim$x
    params <- sim$params
    
    density_curve_x <- create_density_curve(
      values = x,
      density_function = function(z) density_continuous(z, params),
      label_name = "X"
    )
    
    ggplot(data.frame(value = x), aes(x = value)) +
      geom_histogram(
        aes(y = after_stat(density)),
        bins = input$bins1,
        fill = "lightblue",
        color = "white"
      ) +
      geom_line(
        data = density_curve_x,
        aes(x = value, y = density),
        color = "red",
        linewidth = 1.2
      ) +
      labs(
        title = "Histogram of X with theoretical density",
        subtitle = "The red curve represents the theoretical density of X",
        x = "X values",
        y = "Density"
      ) +
      theme_minimal(base_size = 14)
  })
  
  output$plot_y_1d <- renderPlot({
    sim <- simulation_1d()
    
    y <- sim$y
    params <- sim$params
    transformation <- sim$transformation
    
    validate(need(length(y) > 1, "No valid Y values are available for plotting."))
    
    density_curve_y <- create_density_curve(
      values = y,
      density_function = function(z) density_transformed_1d(z, params, transformation),
      label_name = "Y"
    )
    
    ggplot(data.frame(value = y), aes(x = value)) +
      geom_histogram(
        aes(y = after_stat(density)),
        bins = input$bins1,
        fill = "lightgreen",
        color = "white"
      ) +
      geom_line(
        data = density_curve_y,
        aes(x = value, y = density),
        color = "red",
        linewidth = 1.2
      ) +
      labs(
        title = "Histogram of Y = g(X) with theoretical density",
        subtitle = "The red curve represents the theoretical density after transformation",
        x = "Y values",
        y = "Density"
      ) +
      theme_minimal(base_size = 14)
  })
  
  output$plot_comparison_1d <- renderPlot({
    sim <- simulation_1d()
    
    x <- sim$x
    y <- sim$y
    params <- sim$params
    transformation <- sim$transformation
    
    validate(need(length(y) > 1, "No valid Y values are available for comparison."))
    
    combined_data <- bind_rows(
      data.frame(value = x, variable = "X"),
      data.frame(value = y, variable = "Y = g(X)")
    )
    
    density_curve_x <- create_density_curve(
      values = x,
      density_function = function(z) density_continuous(z, params),
      label_name = "X"
    )
    
    density_curve_y <- create_density_curve(
      values = y,
      density_function = function(z) density_transformed_1d(z, params, transformation),
      label_name = "Y = g(X)"
    )
    
    combined_density <- bind_rows(density_curve_x, density_curve_y)
    
    ggplot(combined_data, aes(x = value)) +
      geom_histogram(
        aes(y = after_stat(density)),
        bins = input$bins1,
        fill = "gray80",
        color = "white"
      ) +
      geom_line(
        data = combined_density,
        aes(x = value, y = density),
        color = "red",
        linewidth = 1.1
      ) +
      facet_wrap(~ variable, scales = "free") +
      labs(
        title = "Comparison between X and Y = g(X)",
        subtitle = "Each histogram is shown with its corresponding theoretical density",
        x = "Values",
        y = "Density"
      ) +
      theme_minimal(base_size = 14)
  })
  
  output$interpretation_1d <- renderUI({
    sim <- simulation_1d()
    
    messages <- automatic_interpretation_1d(
      x = sim$x,
      y = sim$y,
      transformation = sim$transformation
    )
    
    tags$ul(lapply(messages, function(message) tags$li(message)))
  })
  
  # ==========================================================
  # 2D SIMULATION
  # ==========================================================
  
  simulation_2d <- eventReactive(input$generate2, {
    validate(
      need(input$n2 >= 10, "Sample size n must be at least 10."),
      need(input$n2 <= 100000, "Sample size n must not exceed 100000.")
    )
    
    set.seed(input$seed2)
    n <- as.integer(input$n2)
    
    if (input$generation2 == "independent") {
      params_x <- list(
        dist = input$dist_x2,
        mu = input$mu_x2,
        sigma = input$sigma_x2,
        lambda = input$lambda_x2,
        a = input$a_x2,
        b = input$b_x2,
        alpha = input$alpha_x2,
        theta = input$theta_x2
      )
      
      params_y <- list(
        dist = input$dist_y2,
        mu = input$mu_y2,
        sigma = input$sigma_y2,
        lambda = input$lambda_y2,
        a = input$a_y2,
        b = input$b_y2,
        alpha = input$alpha_y2,
        theta = input$theta_y2
      )
      
      validate(
        need(input$dist_x2 != "normal" || params_x$sigma > 0, "For X normal distribution, sigma must be strictly positive."),
        need(input$dist_x2 != "exponential" || params_x$lambda > 0, "For X exponential distribution, lambda must be strictly positive."),
        need(input$dist_x2 != "gamma" || params_x$alpha > 0, "For X gamma distribution, alpha must be strictly positive."),
        need(input$dist_x2 != "gamma" || params_x$theta > 0, "For X gamma distribution, theta must be strictly positive."),
        need(input$dist_x2 != "uniform" || params_x$b > params_x$a, "For X uniform distribution, b must be greater than a."),
        
        need(input$dist_y2 != "normal" || params_y$sigma > 0, "For Y normal distribution, sigma must be strictly positive."),
        need(input$dist_y2 != "exponential" || params_y$lambda > 0, "For Y exponential distribution, lambda must be strictly positive."),
        need(input$dist_y2 != "gamma" || params_y$alpha > 0, "For Y gamma distribution, alpha must be strictly positive."),
        need(input$dist_y2 != "gamma" || params_y$theta > 0, "For Y gamma distribution, theta must be strictly positive."),
        need(input$dist_y2 != "uniform" || params_y$b > params_y$a, "For Y uniform distribution, b must be greater than a.")
      )
      
      x <- generate_continuous_sample(n, params_x)
      y <- generate_continuous_sample(n, params_y)
    }
    
    if (input$generation2 == "bivariate_normal") {
      validate(
        need(input$sigma_x_bvn2 > 0, "sigma_X must be strictly positive."),
        need(input$sigma_y_bvn2 > 0, "sigma_Y must be strictly positive."),
        need(input$rho_bvn2 > -1 && input$rho_bvn2 < 1, "rho must satisfy -1 < rho < 1.")
      )
      
      pair_data <- generate_bivariate_normal(
        n = n,
        mu_x = input$mu_x_bvn2,
        mu_y = input$mu_y_bvn2,
        sigma_x = input$sigma_x_bvn2,
        sigma_y = input$sigma_y_bvn2,
        rho = input$rho_bvn2
      )
      
      x <- pair_data$X
      y <- pair_data$Y
    }
    
    z <- apply_transformation_2d(
      x = x,
      y = y,
      transformation = input$transformation2
    )
    
    data <- data.frame(X = x, Y = y, Z = z)
    
    list(
      data = data,
      generation_mode = input$generation2,
      transformation = input$transformation2
    )
  }, ignoreNULL = FALSE)
  
  output$summary_text_2d <- renderPrint({
    sim <- simulation_2d()
    data <- sim$data
    
    cat("Generation mode:", sim$generation_mode, "\n")
    cat("Selected transformation:", sim$transformation, "\n")
    cat("Sample size:", nrow(data), "\n")
    cat("Empirical covariance Cov(X,Y):", round(cov(data$X, data$Y), 6), "\n")
    cat("Empirical correlation Cor(X,Y):", round(cor(data$X, data$Y), 6), "\n")
  })
  
  output$stats_2d <- renderDT({
    sim <- simulation_2d()
    data <- sim$data
    
    datatable(
      summary_statistics_2d(data$X, data$Y, data$Z),
      rownames = FALSE,
      options = list(
        pageLength = 10,
        dom = "t"
      )
    )
  })
  
  output$cov_cor_2d <- renderDT({
    sim <- simulation_2d()
    data <- sim$data
    
    cov_cor_table <- data.frame(
      Indicator = c("Empirical covariance Cov(X,Y)", "Empirical correlation Cor(X,Y)"),
      Value = round(c(cov(data$X, data$Y), cor(data$X, data$Y)), 6)
    )
    
    datatable(
      cov_cor_table,
      rownames = FALSE,
      options = list(
        pageLength = 5,
        dom = "t"
      )
    )
  })
  
  output$scatter_2d <- renderPlot({
    sim <- simulation_2d()
    data <- sim$data
    
    ggplot(data, aes(x = X, y = Y)) +
      geom_point(alpha = 0.45) +
      labs(
        title = "Scatterplot of generated pairs (Xᵢ, Yᵢ)",
        subtitle = paste("Empirical correlation:", round(cor(data$X, data$Y), 4)),
        x = "X",
        y = "Y"
      ) +
      theme_minimal(base_size = 14)
  })
  
  output$histograms_2d <- renderPlot({
    sim <- simulation_2d()
    data <- sim$data
    
    long_data <- bind_rows(
      data.frame(value = data$X, variable = "X"),
      data.frame(value = data$Y, variable = "Y"),
      data.frame(value = data$Z, variable = "Z = h(X,Y)")
    )
    
    ggplot(long_data, aes(x = value)) +
      geom_histogram(
        aes(y = after_stat(density)),
        bins = input$bins2,
        fill = "gray80",
        color = "white"
      ) +
      geom_density(linewidth = 1.1, color = "red", na.rm = TRUE) +
      facet_wrap(~ variable, scales = "free") +
      labs(
        title = "Histograms of X, Y, and Z",
        subtitle = "The red curve is the empirical density estimate",
        x = "Values",
        y = "Density"
      ) +
      theme_minimal(base_size = 14)
  })
  
  output$hist_z_2d <- renderPlot({
    sim <- simulation_2d()
    data <- sim$data
    
    ggplot(data, aes(x = Z)) +
      geom_histogram(
        aes(y = after_stat(density)),
        bins = input$bins2,
        fill = "lightgreen",
        color = "white"
      ) +
      geom_density(linewidth = 1.2, color = "red", na.rm = TRUE) +
      labs(
        title = "Histogram of Z = h(X,Y)",
        subtitle = "The red curve is the empirical density estimate",
        x = "Z values",
        y = "Density"
      ) +
      theme_minimal(base_size = 14)
  })
  
  output$rho_comparison_2d <- renderPlot({
    n <- as.integer(input$n2)
    
    validate(
      need(input$sigma_x_bvn2 > 0, "sigma_X must be strictly positive."),
      need(input$sigma_y_bvn2 > 0, "sigma_Y must be strictly positive.")
    )
    
    rho_values <- c(0, 0.5, -0.5)
    
    comparison_data <- do.call(
      rbind,
      lapply(rho_values, function(rho_value) {
        set.seed(input$seed2 + round((rho_value + 1) * 1000))
        
        sample_data <- generate_bivariate_normal(
          n = n,
          mu_x = input$mu_x_bvn2,
          mu_y = input$mu_y_bvn2,
          sigma_x = input$sigma_x_bvn2,
          sigma_y = input$sigma_y_bvn2,
          rho = rho_value
        )
        
        sample_data$rho_case <- paste0("rho = ", rho_value)
        sample_data
      })
    )
    
    ggplot(comparison_data, aes(x = X, y = Y)) +
      geom_point(alpha = 0.4) +
      facet_wrap(~ rho_case) +
      labs(
        title = "Visual comparison of bivariate normal samples",
        subtitle = "rho = 0 shows weak/no linear relation; rho = 0.5 positive relation; rho = -0.5 negative relation",
        x = "X",
        y = "Y"
      ) +
      theme_minimal(base_size = 14)
  })
  
  output$interpretation_2d <- renderUI({
    sim <- simulation_2d()
    data <- sim$data
    
    messages <- automatic_interpretation_2d(
      x = data$X,
      y = data$Y,
      z = data$Z,
      generation_mode = sim$generation_mode,
      transformation = sim$transformation
    )
    
    tags$ul(lapply(messages, function(message) tags$li(message)))
  })
}

# ============================================================
# RUN APPLICATION
# ============================================================

shinyApp(ui = ui, server = server)



