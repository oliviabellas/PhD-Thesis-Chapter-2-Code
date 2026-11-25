library(lme4)
library(lmerTest)
library(emmeans)

mod_fact <- lmer(
  FACT_Cog ~ Timepoint + (1 | ID),
  data = df_fact,
  REML = TRUE
)

summary(mod_fact)

anova(
  mod_fact,
  type = 3,
  ddf = "Satterthwaite"
)
emm_fact <- emmeans(
  mod_fact,
  ~ Timepoint,
  lmer.df = "satterthwaite"
)

fact_contrasts <- contrast(
  emm_fact,
  method = "trt.vs.ctrl",
  ref = 1,
  adjust = "holm"
)

fact_results <- as.data.frame(
  fact_contrasts
)

fact_results
