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

# Must have renv package installed
renv::activate()
renv::restore() 

library(DBI)
library(dplyr)
library(log4r)
library(CDMConnector)
library(here)
library(DrugUtilisation)
library(tidyr)
library(IncidencePrevalence)
library(RPostgres)
library(PatientProfiles)
library(CodelistGenerator)
library(readr)

formats <- read_csv("formats.csv")

db_name     <- Sys.getenv("...")
host <- Sys.getenv("...")
user     <- Sys.getenv("...")
password <- Sys.getenv("...")
port <- Sys.getenv("...")

output_folder <- here("Results", db_name)

if (!dir.exists(output_folder)) {
  dir.create(output_folder, recursive = TRUE)
}


db <- dbConnect(RPostgres::Postgres(),
                dbname = db_name,
                port = port,
                host = host,
                user = user,
                password = password)

# The name of the schema that contains the OMOP CDM with patient-level data
cdm_database_schema <- "..."

# The name of the schema where results tables will be created 
results_database_schema <- "..."

stem_table <- "..."

# minimum counts that can be displayed according to data governance
minimum_counts <- 5

# cretae cdm object
cdm <- CDMConnector::cdm_from_con(
  con = db,
  cdm_schema = cdm_database_schema,
  write_schema = results_database_schema
)


# check database connection
# running the next line should give you a count of your person table
cdm$person %>% 
  tally()

# Run the study ------
source(here("RunAnalysis.R"))
# after the study is run you should have a zip folder in your output folder to share

print("Done!")
print("-- If all has worked, there should now be a zip folder with your results in the output folder to share")
print("-- Thank you for running the study!")
