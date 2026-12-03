

sample_metadata <- tibble::tribble(
  ~GSM,          ~group,          ~phase,             ~replicate,
  
  "GSM8666381",  "Naive",         "baseline",          1,
  "GSM8666382",  "Naive",         "baseline",          2,
  "GSM8666383",  "Naive",         "baseline",          3,
  "GSM8666384",  "Naive",         "baseline",          4,
  
  "GSM8666385",  "BCG",           "post_vaccination",  1,
  "GSM8666386",  "BCG",           "post_vaccination",  2,
  "GSM8666387",  "BCG",           "post_vaccination",  3,
  "GSM8666388",  "BCG",           "post_vaccination",  4,
  
  "GSM8666389",  "DeltaSigH",     "post_vaccination",  1,
  "GSM8666390",  "DeltaSigH",     "post_vaccination",  2,
  "GSM8666391",  "DeltaSigH",     "post_vaccination",  3,
  "GSM8666392",  "DeltaSigH",     "post_vaccination",  4,
  
  "GSM8666393",  "Unvaccinated",  "post_infection",    1,
  "GSM8666394",  "Unvaccinated",  "post_infection",    2,
  "GSM8666395",  "Unvaccinated",  "post_infection",    3,
  
  "GSM8666396",  "BCG",           "post_infection",    1,
  "GSM8666397",  "BCG",           "post_infection",    2,
  "GSM8666398",  "BCG",           "post_infection",    3,
  "GSM8666399",  "BCG",           "post_infection",    4,
  
  "GSM8666400",  "DeltaSigH",     "post_infection",    1,
  "GSM8666401",  "DeltaSigH",     "post_infection",    2,
  "GSM8666402",  "DeltaSigH",     "post_infection",    3,
  "GSM8666403",  "DeltaSigH",     "post_infection",    4 
  )



# create a clean condition variable such as:
sample_metadata <- sample_metadata |> mutate(condition = case_when(
  group == "Naive" ~ "Naive",
  group == "BCG" & phase == "post_vaccination" ~ "BCG_postVac",
  group == "DeltaSigH" & phase == "post_vaccination" ~ "DeltaSigH_postVac",
  group == "Unvaccinated" & phase == "post_infection" ~ "Unvaccinated_postInf",
  group == "BCG" & phase == "post_infection" ~ "BCG_postInf",
  group == "DeltaSigH" & phase == "post_infection" ~ "DeltaSigH_postInf"
))

write.csv(sample_metadata, '~/Documents/PostDoc/2025/others/Ian/IAN/NHP_project/nhp_sample_metadata.csv')

sample_metadata <- sample_metadata |>
  mutate(
    timepoint = case_when(
      phase == "baseline" ~ "Week-1",
      phase == "post_vaccination" ~ "Week_3",
      phase == "post_infection" ~ "Week_3"
    ),
    
    stage = case_when(
      phase == "baseline" ~ "Pre_vaccination",
      phase == "post_vaccination" ~ "Vaccination_phase",
      phase == "post_infection" ~ "Infection_phase"
    ),
    
    condition = case_when(
      group == "Naive" ~ "Naive",
      group == "BCG" & phase == "post_vaccination" ~ "BCG_postVac",
      group == "DeltaSigH" & phase == "post_vaccination" ~ "DeltaSigH_postVac",
      group == "Unvaccinated" & phase == "post_infection" ~ "Unvaccinated_postInf",
      group == "BCG" & phase == "post_infection" ~ "BCG_postInf",
      group == "DeltaSigH" & phase == "post_infection" ~ "DeltaSigH_postInf"
    )
  )


sample_metadata <- sample_metadata |>
  mutate(
    group = factor(
      group,
      levels = c(
        "Naive",
        "Unvaccinated",
        "BCG",
        "DeltaSigH"
      )
    ),
    
    phase = factor(
      phase,
      levels = c(
        "baseline",
        "post_vaccination",
        "post_infection"
      )
    ),
    
    condition = factor(
      condition,
      levels = c(
        "Naive",
        "BCG_postVac",
        "DeltaSigH_postVac",
        "Unvaccinated_postInf",
        "BCG_postInf",
        "DeltaSigH_postInf"
      )
    )
  )

write.csv(sample_metadata, '~/Documents/PostDoc/2025/others/Ian/IAN/NHP_project/nhp_sample_metadata.csv')

pseudoB <- read_csv('~/Desktop/pseudobulk/pseudobulk_metadata_with_library_sizes.csv')

# extract GSM from your current IDs:
pb_metadata <- pseudoB %>%
  mutate(
    GSM = sub("_.*$", "", sample_id)
  ) %>%
  left_join(
    sample_metadata,
    by = "GSM"
  )
write.csv(pb_metadata, '~/Documents/PostDoc/2025/others/Ian/IAN/NHP_project/pseudobulk_metadata.csv')



a <- read.csv('~/Documents/PostDoc/2025/others/Ian/IAN/NHP_project/pseudobulk_metadata.csv')
















