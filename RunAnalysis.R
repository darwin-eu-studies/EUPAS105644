# Copyright 2026 European Medicines Agency
#
# This software is developed by the DARWIN EU Coordination Centre
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#
# This study code contains unmodified open source dependencies.

log_file <- paste0(output_folder, "/log.txt")

logger <- create.logger()
logfile(logger) <- log_file
level(logger) <- "INFO"

# if SIDIAP filter cdm$drug_exposure
if (db_name == "SIDIAP") {
  info(logger, "FILTER DRUG EXPOSURE TABLE")
  cdm$drug_exposure <- cdm$drug_exposure %>%
    filter(drug_type_concept_id == 32839) %>%
    compute()
}


if (db_name == "cdm_gold_202207") {
  info(logger, "CHANGE CPRD DRUG EXPOSURE TABLE")
  cdm$drug_exposure <- cdm$drug_exposure %>%
    mutate(drug_concept_id = if_else(drug_source_value == "82212021",
                                     "35603851",
                                     drug_concept_id
    ))
}



# Load concepts required

info(logger, "Load concepts required")

naloxone_concept <- readr::read_csv(here(
  "ConceptSets", "Naloxone",
  list.files(path = here(
    "ConceptSets",
    "Naloxone"
  ))
), show_col_types = FALSE)


naloxone_concept_list <- list(
  "injection" = naloxone_concept[naloxone_concept$...3 == "I",]$Id,
  "nasal" = c(naloxone_concept[naloxone_concept$...3 == "S",]$Id, 995258),
  "all" = c(naloxone_concept$Id, 995258)
)

opioids_abuse_concept <- readr::read_csv(here(
  "ConceptSets", "OpioidsAbuse",
  list.files(path = here(
    "ConceptSets",
    "OpioidsAbuse"
  ))
), show_col_types = FALSE)

opioids_abuse_concept_list <- list(
  "opioid_abuse" = opioids_abuse_concept$concept.CONCEPT_ID
)

opioids_overdose_concept <- readr::read_csv(here(
  "ConceptSets", "OpioidsOverdose",
  list.files(path = here(
    "ConceptSets",
    "OpioidsOverdose"
  ))
), show_col_types = FALSE)

opioids_overdose_list <- list(
  "opioids_overdose" = opioids_overdose_concept$concept_id
)

# Create table names
thn_cohort_name <- paste0(stem_table, "_naloxone")
nasal_cohort_name <- paste0(stem_table, "_nasal")
denominator_name <- paste0(stem_table, "_denom")
opioid_abuse_cohort_name <- paste0(stem_table, "_op_abs")
denominator_opioid_abuse <- paste0(stem_table, "_denom_op_abs")

new_user_7_washout <- paste0(stem_table, "_newuser_7_wo")
new_user_180_washout <- paste0(stem_table, "_newuser_180_wo")

#----- population level : Naxolone THN use -----

info(logger, "Get patient level naloxone cohort")

## instantiate users ----

cdm <- generateDrugUtilisationCohortSet(
  cdm = cdm,
  name = thn_cohort_name,
  conceptSet = naloxone_concept_list,
  gapEra = 0
)



info(logger, "Run IncidencePrevalence for naloxone (stratified by injection and nasal)")


#  denominator population ----

cdm <- generateDenominatorCohortSet(
  cdm = cdm,
  name = denominator_name,
  cohortDateRange = as.Date(c("2017-01-01", "2022-12-31")),
  ageGroup = list(
    c(1, 150), c(1, 19), c(20, 39), c(40, 59),
    c(60, 79), c(80, 150)
  ),
  sex = c("Both", "Female", "Male"),
  # daysPriorHistory = 365,
  requirementInteractions = FALSE,
  overwrite = TRUE
)




inc_naloxone <- estimateIncidence(
  cdm = cdm,
  denominatorTable = denominator_name,
  outcomeTable = thn_cohort_name,
  interval = "years",
  completeDatabaseIntervals = FALSE,
  outcomeWashout = 180,
  repeatedEvents = TRUE,
  minCellCount = minimum_counts
)


## incidence ----


## prevalence ----
prev_naloxone <- estimatePeriodPrevalence(
  cdm = cdm,
  denominatorTable = denominator_name,
  outcomeTable = thn_cohort_name,
  outcomeLookbackDays = 0,
  interval = "years",
  completeDatabaseIntervals = FALSE,
  fullContribution = FALSE, # to check
  minCellCount = minimum_counts
)

#----- population level : Opioids abuse -----

info(logger, "Get Opioid abuse cohort")


# instantiate opioids abuse

cdm <- generateConceptCohortSet(cdm,
                                name = opioid_abuse_cohort_name,
                                conceptSet = opioids_abuse_concept_list,
                                end = "observation_period_end_date",
                                overwrite = TRUE
)

cdm <- generateDenominatorCohortSet(
  cdm = cdm,
  name = denominator_opioid_abuse,
  cohortDateRange = as.Date(c("2017-01-01", "2022-12-31")),
  ageGroup = list(
    c(1, 150), c(1, 19), c(20, 39), c(40, 59),
    c(60, 79), c(80, 150)
  ),
  sex = c("Both", "Female", "Male"),
  # daysPriorHistory = 365,
  targetCohortTable = opioid_abuse_cohort_name,
  targetCohortId = 1,
  requirementInteractions = FALSE,
  overwrite = TRUE
)

info(logger, "Run IncidencePrevalence for opioid abuse")

## denominator population ----
## incidence ----
inc_opioid_abuse <- estimateIncidence(
  cdm = cdm,
  denominatorTable = denominator_opioid_abuse,
  outcomeTable = thn_cohort_name,
  interval = "years",
  completeDatabaseIntervals = FALSE,
  outcomeWashout = 180,
  repeatedEvents = TRUE,
  minCellCount = minimum_counts
)

## prevalence ----
prev_opioid_abuse <- estimatePeriodPrevalence(
  cdm = cdm,
  denominatorTable = denominator_opioid_abuse,
  outcomeTable = thn_cohort_name,
  outcomeLookbackDays = 0,
  interval = "years",
  completeDatabaseIntervals = FALSE,
  fullContribution = FALSE, # to check
  minCellCount = minimum_counts
)

exportIncidencePrevalenceResults(
  resultList = list(
    "Prevalence of naloxone" = prev_naloxone,
    "Incidence of naloxone" = inc_naloxone,
    "Prevalence of opioid abuse" = prev_opioid_abuse,
    "Incidence of opioid abuse" = inc_opioid_abuse
  ),
  zipName = paste0(db_name, "_NaloxoneIncPre"),
  outputFolder = output_folder
)



inc_all <- attributes(inc_naloxone)$attrition
pre_all <- attributes(prev_naloxone)$attrition

inc_opioid <- attributes(inc_opioid_abuse)$attrition
pre_opioid <- attributes(prev_opioid_abuse)$attrition


write_csv(inc_all, paste0(output_folder, "/attrition_inc_all.csv"))
write_csv(pre_all, paste0(output_folder, "/attrition_pre_all.csv"))
write_csv(inc_opioid, paste0(output_folder, "/attrition_inc_opioid_abuse.csv"))
write_csv(pre_opioid, paste0(output_folder, "/attrition_pre_opioid_abuse.csv"))




# 
# #----- patient level ----

info(logger, "Get new user cohort (wash out 7) for naloxone for patient level thn use")

all_thn_list <- list("all" = c(naloxone_concept$Id, 995258))

cdm <- generateDrugUtilisationCohortSet(
  cdm = cdm,
  name = new_user_7_washout,
  conceptSet = all_thn_list,
  limit = "all",
  # daysPriorObservation = 365,
  priorUseWashout = 7,
  gapEra = 0,
  cohortDateRange = as.Date(c("2017-01-01", "2022-12-31"))
)


info(logger, "Get new user cohort (wash out 180) for naloxone for patient level thn use")

cdm <- generateDrugUtilisationCohortSet(
  cdm = cdm,
  name = new_user_180_washout,
  conceptSet = all_thn_list,
  limit = "all",
  # daysPriorObservation = 365,
  priorUseWashout = 180,
  gapEra = 0,
  cohortDateRange = as.Date(c("2017-01-01", "2022-12-31"))
)



# info(logger, "Characteristics (table one)")
# 
# #----- Table one including opioids overdose (in Cohorts folder)-----
# conditions <- paste0(stem_table, "conditions")
# medications <- paste0(stem_table, "medications")
# 
# # instantiate medications
# info(logger, "Instantiate medications")
# codelistMedications <- codesFromConceptSet(here("Cohorts", "Medications"), cdm)
# cdm <- CDMConnector::generateConceptCohortSet(cdm,
#                                 name = medications,
#                                 conceptSet = codelistMedications,
#                                 end = "event_end_date",
#                                 overwrite = TRUE
# )
# 
# 
#                        
#                        
# # instantiate conditions
# info(logger, "Instantiate conditions")
# codelistConditions <- codesFromConceptSet(here("Cohorts", "Conditions"), cdm)
# cdm <- CDMConnector::generateConceptCohortSet(cdm,
#                                 name = conditions,
#                                 conceptSet = codelistConditions,
#                                 end = "event_end_date",
#                                 overwrite = TRUE
# )
# 
# 
# 
# if (cdm[[new_user_7_washout]] %>%
#     dplyr::count() %>%
#     dplyr::pull() > 0) {
#   table_one_washout_7 <- cdm[[new_user_7_washout]] %>%
#     mutate(cohort_end_date = as.Date(cohort_end_date)) %>%
#     summariseCharacteristics(
#       ageGroup = list(c(0, 19), c(20, 39), c(40, 59), c(60, 79), c(80, 150)),
#       tableIntersect = list(
#         "Visits" = list(
#           tableName = "visit_occurrence", value = "count", window = c(-365, 0)
#         )
#       ),
#       cohortIntersect = list(
#         "Medications" = list(
#           targetCohortTable = medications, value = "flag", window = c(-365, 0)
#         ),
#         "Conditions" = list(
#           targetCohortTable = conditions, value = "flag", window = c(-Inf, 0)
#         )
#       ),
#       minCellCount = minimum_counts
#     )
#   
#   write_csv(table_one_washout_7, here(output_folder, "table_one_washout_7.csv"))
# } else {
#   info(logger, "New user (7 washout) cohort empty, no table one created")
# }
# 
# 
# 
# if (cdm[[new_user_180_washout]] %>%
#     dplyr::count() %>%
#     dplyr::pull() > 0) {
#   table_one_washout_180 <- cdm[[new_user_180_washout]] %>%
#     mutate(cohort_end_date = as.Date(cohort_end_date)) %>%
#     summariseCharacteristics(
#       ageGroup = list(c(0, 19), c(20, 39), c(40, 59), c(60, 79), c(80, 150)),
#       tableIntersect = list(
#         "Visits" = list(
#           tableName = "visit_occurrence", value = "count", window = c(-365, 0)
#         )
#       ),
#       cohortIntersect = list(
#         "Medications" = list(
#           targetCohortTable = medications, value = "flag", window = c(-365, 0)
#         ),
#         "Conditions" = list(
#           targetCohortTable = conditions, value = "flag", window = c(-Inf, 0)
#         )
#       ),
#       minCellCount =  minimum_counts
#     )
#   write_csv(table_one_washout_180, here(output_folder, "table_one_washout_180.csv"))
# } else {
#   info(logger, "New user (180 days washout) cohort empty, no table one created")
# }
# 
# 
# 





info(logger, "Get THN package")
# 
# #----- Number of THN prescription per THN user,  median,  mean, max,... -------
# 
thn_prescription_7_washout <- cdm[[new_user_7_washout]] %>%
  addDrugUse(cdm,
             ingredientConceptId = 1114220,
             conceptSet = all_thn_list,
             gapEra = 0,
             dose = FALSE,
             eraJoinMode = "Zero",
             overlapMode = "Sum",
             sameIndexMode = "Sum",
             durationRange = c(1, Inf),
             dailyDoseRange = c(0, Inf)
  ) %>%
  dplyr::collect()

thn_prescription_180_washout <- cdm[[new_user_180_washout]] %>%
  addDrugUse(cdm,
             ingredientConceptId = 1114220,
             conceptSet = all_thn_list,
             gapEra = 0,
             eraJoinMode = "Zero",
             overlapMode = "Sum",
             sameIndexMode = "Sum",
             durationRange = c(1, Inf),
             dailyDoseRange = c(0, Inf)
  ) %>%
  dplyr::collect()


if (thn_prescription_7_washout %>%
    dplyr::count() %>%
    dplyr::pull() > 0) {
  thn_sum_7_washout <- thn_prescription_7_washout %>%
    summariseResult(
      variables = list(numericVariables = "initial_quantity"),
      functions = list(numericVariables = c("mean", "median", "q25", "q75"))
    )
  write_csv(thn_sum_7_washout, here(output_folder, "thn_package_7_washout.csv"))
} else {
  info(logger, "No THN package found (7 washout)")
}

if (thn_prescription_180_washout %>%
    dplyr::count() %>%
    dplyr::pull() > 0) {
  thn_sum_180_washout <- thn_prescription_180_washout %>%
    summariseResult(
      variables = list(numericVariables = "initial_quantity"),
      functions = list(numericVariables = c("mean", "median", "q25", "q75"))
    )
  write_csv(thn_sum_180_washout, here(output_folder, "thn_package_180_washout.csv"))
} else {
  info(logger, "No THN package found (180 washout)")
}

info(logger, "export THN number of initial packages")

# zip all results and remove csv
info(logger, "zip all results")

if (length(list.files(output_folder, full.names = TRUE)) != 0) {
  zip(
    zipfile = file.path(paste0(output_folder, "/Results_", db_name, ".zip")),
    files = list.files(output_folder, full.names = TRUE),
    extras = "-j"
  )
  # file.remove(file.path(output_folder, dir(path = output_folder, pattern = "*.csv")))
} else {
  info(logger, "no result to zip")
}
