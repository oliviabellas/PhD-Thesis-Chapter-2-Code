# ============================================================
# Q-Q PLOTS
# ============================================================

pdf(
  "BDNF_and_24_metabolite_residual_QQ_plots.pdf",
  width = 7,
  height = 7
)

# BDNF
qqnorm(
  residuals(model_bdnf),
  main = "BDNF_pro residuals"
)
qqline(
  residuals(model_bdnf)
)

# 24 metabolites
for(met in metabolites_24) {

  res <- residuals(
    diagnostic_models[[met]]
  )

  qqnorm(
    res,
    main = paste0(
      unname(metabolite_labels[met]),
      " residuals"
    )
  )

  qqline(res)
}

dev.off()
