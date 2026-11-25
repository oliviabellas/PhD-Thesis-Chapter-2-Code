fact_bdnf_data <- predict_all %>%
  filter(
    !is.na(ID),
    !is.na(BDNF_pro),
    !is.na(FACT_Cog)
  )

rm_result <- rmcorr(
  participant = ID,
  measure1 = BDNF_pro,
  measure2 = FACT_Cog,
  dataset = fact_bdnf_data
)

rm_result
