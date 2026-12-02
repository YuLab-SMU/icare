library(shiny)
library(icare)
library(shinydashboard)
library(DT)
library(mlr3)
library(mlr3proba)
library(mlr3extralearners)
# icare checks these optional packages dynamically when prediction is requested.
# Declare them explicitly so rsconnect includes them in the cloud bundle.
library(mlr3tuning)
library(mlr3tuningspaces)
library(paradox)
library(mlr3learners)
library(tidyverse)
library(data.table)
library(mboost)
library(survival)
options(shiny.maxRequestSize = 10 * 1024^2)

model <- readRDS("model.rds")
stopifnot(inherits(model, "PrognosiX"))
manager <- icare::New_Prog_Manager(model)
# Exercise the actual prediction path in the deployed runtime before serving UI.
local({
  example <- read.csv("www/example.csv", row.names = 1, check.names = FALSE)
  result <- manager$prog_predict(example, cutoff_method = "median", return_scores = TRUE)
  stopifnot(nrow(result) == nrow(example), all(is.finite(result$risk_score)),
            all(!is.na(result$risk_group)))
  message("ICARE survival startup prediction PASS: ", nrow(result),
          " artificial profiles; scores=", paste(result$risk_score, collapse = ","))
})
features <- model@best.model$features
icare::use_app_theme_grey()
icare::set_prog_app_text(
  title = "GBSG | Breast Cancer Recurrence-Free Survival",
  citation_text = "German Breast Cancer Study Group; survival::gbsg."
)
app <- icare::launch_prog_deploy_app(
  manager, title = "GBSG | Breast Cancer Recurrence-Free Survival",
  var_dict = data.frame(Feature = features, Description = unname(c(age = "Age", size = "Tumor size", grade = "Tumor grade", nodes = "Positive lymph nodes", er = "Estrogen receptor", pgr = "Progesterone receptor")[features]),
                        Units = unname(c(age = "years", size = "mm", grade = "1–3", nodes = "count", er = "fmol/L", pgr = "fmol/L")[features])),
  project_info = list(
    abstract = paste("Boosted Cox model fitted to 481 GBSG training cases; 205 cases were held out.",
                     "Enter the required predictors or upload a batch CSV to obtain risk scores and risk groups.",
                     "Example CSV profiles are artificial and are provided for interface testing."),
    citation = "German Breast Cancer Study Group; survival::gbsg."
  )
)
app
