
library(tidyverse)
library(lubridate)
library(ggforce)

setwd("~/Downloads")

results <- readRDS("./results/results_contactanalysis.rds") |> 
  filter(type == "community",
         grepl(x = sample, pattern = "risk"))

# Summary results by round and age group (with bias-corrected bootstrap intervals)
results_agerisk <- results  |> 
  select(sample, type, round, part_age_group, cnt_age_group, starts_with(c("m_smt.", "m_obs."))) |> 
  pivot_longer(cols = starts_with(c("m_smt.", "m_obs.")), 
               names_to = c( ".value", "i"), 
               names_pattern = "(m_smt|m_obs)(.*)") |> 
  group_by(sample, type, round, part_age_group, i) |> 
  summarise(m_smt_bs = sum(m_smt),
            m_obs_bs = sum(m_obs))  |> 
  group_by(sample, type, round, part_age_group) |> 
  summarise(m_smt_lower = quantile(m_smt_bs, 0.025),
            m_smt_upper = quantile(m_smt_bs, 0.975)) |> 
  left_join(results |> 
              group_by(sample, type, round, part_age_group) |> 
              summarise(m_smt = sum(m_smt),
                        m_obs = sum(m_obs),
                        n_part = mean(n_part))) 

results_agerisk |> write_csv(file = "./results/results_agerisk.csv")



# get figures for all unique rounds
results_agerisk <- read_csv("results_agerisk.csv")

results_agerisk <- results_agerisk %>%
  mutate(age_group = part_age_group, 
         age_group = factor(
           age_group,
           levels = c("0-4", "5-9", "10-19", "20-29",
                      "30-39", "40-49", "50-59", "60-69",
                      "70-79", "80+"),
           labels = c("[0,5)", "[5,10)", "[10,20)", "[20,30)",
                      "[30,40)", "[40,50)", "[50,60)", "[60,70)",
                      "[70,80)", "80+")
         )
  )

rounds <- unique(results_agerisk$round)

for (r in rounds) {
  
  df_r <- results_agerisk |> filter(round == r)
  
  p <- df_r |> 
    ggplot(aes(x = age_group, y = m_smt, fill = sample)) +
    geom_bar(stat = "identity",
             position = position_dodge(width = 0.9), colour = "black") +
    geom_errorbar(aes(ymin = m_smt_lower, ymax = m_smt_upper, colour= sample),
                  position = position_dodge(width = 0.9),
                  width = 0, size=5) +
    geom_errorbar(aes(ymin = m_smt_lower, ymax = m_smt_upper),
                  position = position_dodge(width = 0.9),
                  width = 0, size=1) +
    theme_minimal() +
    theme(panel.grid = element_blank()) +
    scale_colour_manual(values = c("#F09235", "#56BCF9"),
                        labels = c("High/medium risk", "Low risk")) + 
    scale_fill_manual(values = c("#F09235", "#56BCF9"),
                      labels = c("High/medium risk", "Low risk")) + 
    theme(legend.position = "inside",
          legend.position.inside = c(0.80,0.9),
          legend.background = element_rect(
            fill = "white",
            colour = "black"
          )) +
    theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 1)) + 
    theme(
      axis.title = element_text(size = 40),
      axis.text  = element_text(size = 30),
      strip.text = element_text(size = 35),
      legend.text = element_text(size = 30),
      legend.title = element_text(size = 35),
      plot.margin = margin(t = 30, r = 20, b = 20, l = 20)   # << extra space ABOVE plot
    ) +
    labs(y = "Average number of contacts",
         x = "Participant age group",
         colour=NULL) +
    guides(fill = "none") +
    scale_y_continuous(limits = c(0,85), expand = c(0,0.5))
  
  # Save with round name in filename
  ggsave(
    filename = paste0("plot_round_", r, ".pdf"),
    plot = p,
    width = 18,
    height = 12
  )
}

