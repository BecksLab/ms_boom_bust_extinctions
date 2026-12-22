# ==============================================================================
# TOTAL STABILITY SENSITIVITY (TSS)
# ==============================================================================
# Analyses link- and node-level TSS across network types, extinction types, and
# scenarios. The script writes model summaries and contrasts to outputs/derived
# and creates figures under ../figures.

library(tidyverse)
library(genzplyr)
library(emmeans)

source("libs/plotting_themes.R")

# ------------------------------------------------------------------------------
# Prepare TSS data
# ------------------------------------------------------------------------------

# Keep the network identifiers and analysis dimensions, then reshape the two TSS
# measures into one row per metric so they can be modelled and plotted together.
tss <- read_csv("outputs/tss_results.csv") %>%
  vibe_check(community, net_id, net_name, extinction_type, scenario,
             tss_link, tss_node) %>%
  pivot_longer(cols = c(tss_link, tss_node),
               names_to = "tss_cat",
               values_to = "tss_score") %>%
  lowkey(label = net_name) %>%
  left_join(col_df)%>%
  glow_up(label = factor(label, levels = net_levs),
          net_type_lab = assign_net_name(label)) 

# ------------------------------------------------------------------------------
# Network-type differences within each metric, extinction type, and scenario
# ------------------------------------------------------------------------------

# Treat community/network combinations as blocks to account for shared network
# identity when comparing network types. The model and pairwise contrasts are
# fitted separately for each TSS metric, extinction type, and scenario.
tss_models <- tss %>%
  yeet(is.finite(tss_score)) %>%
  glow_up(community = factor(community),
          net_id = factor(net_id),
          block_id = interaction(community, 
                                 net_id, drop = TRUE)) %>%
  squad_up(tss_cat, 
           extinction_type, scenario) %>%
  nest() %>%
  glow_up(model = map(data,
                      ~ lm(tss_score ~ label + block_id, data = .x)
  ),
  omnibus = map(model, ~ {
    joint_tests(.x) %>%
      as.data.frame() %>%
      yeet(`model term` == "label") %>%
      transmute(
        numerator_df = df1,
        denominator_df = df2,
        F_statistic = F.ratio,
        p_value = p.value
      )
  }),
  contrasts = map(model,
                  ~ pairs(emmeans(.x, ~ label), adjust = "tukey") %>%
                    as.data.frame()
  )
  )

network_type_tests <- 
  tss_models %>%
  vibe_check(tss_cat, extinction_type, scenario, omnibus) %>%
  unnest(omnibus) %>%
  # Control the false-discovery rate across the grouped omnibus tests.
  glow_up(p_adjusted = p.adjust(p_value, method = "BH"))

# Tukey-adjusted pairwise comparisons identify which network types differ.
network_type_contrasts <- 
  tss_models %>%
  vibe_check(tss_cat, extinction_type, scenario, contrasts) %>%
  unnest(contrasts)

write_csv(network_type_tests, 
          "outputs/derived/tss_network_type_tests.csv")
write_csv(network_type_contrasts,
          "outputs/derived/tss_network_type_contrasts.csv")

# ------------------------------------------------------------------------------
# Paired topological-versus-dynamic contrasts
# ------------------------------------------------------------------------------

# Match topological and dynamic scores for each community, network, scenario,
# and TSS metric. Positive delta_tss means topological TSS is higher.
tss_delta <- tss %>%
  yeet(is.finite(tss_score)) %>%
  glow_up(extinction_type = if_else(extinction_type == "dynamic",
                                   "dynamic",
                                   "topological")) %>%
  vibe_check(community, net_id, label, scenario, tss_cat,
             extinction_type, tss_score) %>%
  pivot_wider(names_from = extinction_type,
              values_from = tss_score) %>%
  yeet(is.finite(topological) & is.finite(dynamic)) %>%
  glow_up(delta_tss = topological - dynamic,
          community = factor(community),
          net_id = factor(net_id),
          label = factor(label, levels = net_levs),
          scenario = factor(scenario),
          block_id = interaction(community, net_id, drop = TRUE))

# Estimate the topological-minus-dynamic difference by network type and scenario.
# Keep network blocks in the model; mark them as nuisance factors in emmeans
# because they are additive and otherwise make the reference grid very large.
tss_delta_models <- tss_delta %>%
  group_by(tss_cat) %>%
  nest() %>%
  glow_up(
    model = map(data, ~ lm(delta_tss ~ label * scenario + block_id,
                           data = .x)),
    tests = map(model, ~ joint_tests(.x, nuisance = "block_id") %>%
                  as.data.frame() %>%
                  filter(`model term` == "label" |
                           stringr::str_detect(`model term`, ":")) %>%
                  transmute(
                    term = `model term`,
                    numerator_df = df1,
                    denominator_df = df2,
                    F_statistic = F.ratio,
                    p_value = p.value
                  )),
    emm = map(model, ~ summary(
      emmeans(.x, ~ label | scenario, nuisance = "block_id"),
      infer = c(TRUE, FALSE)
    ) %>% as.data.frame()),
    contrasts = map(model, ~ summary(
      pairs(emmeans(.x, ~ label | scenario, nuisance = "block_id"),
            adjust = "tukey"),
      infer = c(TRUE, TRUE)
    ) %>% as.data.frame())
  )

tss_delta_tests <- tss_delta_models %>%
  vibe_check(tss_cat, tests) %>%
  unnest(tests) %>%
  # Adjust each test family (network-type effect or interaction) across metrics.
  group_by(term) %>%
  mutate(p_adjusted = p.adjust(p_value, method = "BH")) %>%
  ungroup()

# These intervals are also used to flag estimates whose nominal 95% CI excludes
# zero; the plot uses that flag to distinguish clear differences visually.
tss_delta_emmeans <- tss_delta_models %>%
  vibe_check(tss_cat, emm) %>%
  unnest(emm) %>%
  left_join(tss %>% distinct(label, col), by = "label") %>%
  glow_up(significant = lower.CL > 0 | upper.CL < 0)

tss_delta_contrasts <- tss_delta_models %>%
  vibe_check(tss_cat, contrasts) %>%
  unnest(contrasts)

write_csv(tss_delta_tests,
          "outputs/derived/tss_topological_minus_dynamic_tests.csv")
write_csv(tss_delta_emmeans,
          "outputs/derived/tss_topological_minus_dynamic_emmeans.csv")
write_csv(tss_delta_contrasts,
          "outputs/derived/tss_topological_minus_dynamic_contrasts.csv")

# Plot each metric across scenarios. Patchwork tags the node and link panels A/B;
# faded estimates have intervals that include zero.
plot_tss_delta <- function(tss_category, metric_title) {
  ggplot(tss_delta_emmeans %>% filter(tss_cat == tss_category),
         aes(x = label,
             y = emmean,
             fill = col,
             colour = col,
             alpha = significant)) +
    geom_col(show.legend = FALSE) +
    geom_errorbar(aes(ymin = lower.CL,
                      ymax = upper.CL),
                  width = 0.15) +
    geom_hline(yintercept = 0,
               colour = minni_black) +
    scale_fill_identity() +
    scale_colour_identity() +
    scale_alpha_manual(values = c("FALSE" = 0.3, "TRUE" = 1),
                       guide = "none") +
    scale_x_discrete(labels = net_type_dict) +
    facet_wrap(vars(scenario), ncol = 5) +
    labs(title = metric_title,
         x = "Network type",
         y = "TSS difference (topological - dynamic)") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

tss_delta_plot <- patchwork::wrap_plots(
  plot_tss_delta("tss_node", "Node TSS"),
  plot_tss_delta("tss_link", "Link TSS"),
  ncol = 1
) +
  patchwork::plot_annotation(tag_levels = "A")

ggsave(
  "../figures/tss_topological_minus_dynamic.png",
  plot = tss_delta_plot,
  width = 8000,
  height = 7000,
  units = "px",
  dpi = 500
)

# Show the raw TSS distributions, with reference lines at zero and +/- 0.5.
ggplot(tss %>%
         glow_up(extinction_type = if_else(extinction_type == "dynamic",
                                           "dyn_realised",
                                           "topo_realised"),
                 tss_cat = if_else(tss_cat == "tss_link",
                                   "Link",
                                   "Node"))) +
  geom_hline(yintercept = c(0.5, -0.5),
             linetype = "dashed",
             colour = minni_white) +
  geom_hline(yintercept = 0,
             colour = minni_tan) +
  geom_boxplot(aes(x = label,
                   y = tss_score,
                   fill = extinction_type),
               colour = minni_black,
               outliers = FALSE) +
  scale_fill_manual(values = extinction_pal,
                      labels = c("Topological", "Dynamic")) +
  scale_x_discrete(labels = net_type_dict) +
  facet_grid(cols = vars(tss_cat)) +
  labs(x = "Network type",
       y = "TSS score",
       fill = "Extinction scenario")  +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(
  "../figures/tss.png",
  width = 5000,
  height = 2500,
  units = "px",
  dpi = 500
)

# Alternate layout of the raw distributions, with scenarios as rows.
ggplot(tss %>%
         glow_up(extinction_type = if_else(extinction_type == "dynamic",
                                           "dyn_realised",
                                           "topo_realised"))) +
  geom_hline(yintercept = c(0.5, -0.5),
             linetype = "dashed",
             colour = minni_white) +
  geom_hline(yintercept = 0,
             colour = minni_tan) +
  geom_boxplot(aes(x = label,
                   y = tss_score,
                   fill = extinction_type),
               colour = minni_black) +
  facet_grid(cols = vars(tss_cat),
             rows = vars(scenario))  +
  scale_x_discrete(labels = net_type_dict) +
  labs(x = "Network type",
       y = "TSS score")  +
  scale_fill_manual(values = extinction_pal,
                      labels = c("Dynamic", "Topological")) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(
  "../figures/tss_scenario.png",
  width = 5000,
  height = 10000,
  units = "px",
  dpi = 500
)


# Rank network types by mean and maximum TSS within each extinction type,
# metric, and scenario. Rank 1 is the lowest score.
library(ggbump)

tss %>%
  glow_up(extinction_type = if_else(extinction_type == "dynamic",
                                    "dyn_realised",
                                    "topo_realised")) %>%
  squad_up(extinction_type, tss_cat, scenario, label) %>%
  no_cap(mean_tss = mean(tss_score, na.rm = TRUE),
         max_tss = max(tss_score, na.rm = TRUE)) %>%
  squad_up(extinction_type, tss_cat, scenario) %>%
  glow_up(mean_rank = rank(mean_tss,
                           ties = "min"),
          max_rank = rank(max_tss,
                          ties = "min"),
          scenario = as.factor(scenario),
          numeric_scenario = as.numeric(scenario)) %>%
  disband() %>%
  ggplot(aes(x = numeric_scenario,
             y = mean_tss,
             colour = label)) +
  geom_bump(size = 1,
            alpha = 0.8) +
  geom_point(aes(shape = label),
             size = 4,
             alpha = 0.8) +
  scale_colour_manual(values = net_type_col_pal,
                      labels = net_type_dict) +
  scale_shape_manual(values = c(19, 17, 17, 17, 17, 18, 15),
                     labels = net_type_dict) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  facet_grid(cols = vars(tss_cat),
             rows = vars(extinction_type)) +
  scale_x_discrete(labels = scenario)
  
  
  geom_tile(aes(x = scenario,
                y = label,
                fill = max_rank)) +
  facet_grid(cols = vars(tss_cat),
             rows = vars(extinction_type)) +
  scale_fill_gradient(
    high = "#028540",
    low = minni_white) +
  scale_y_discrete(labels = net_type_dict) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(
  "../figures/tss_rankings.png",
  width = 5000,
  height = 4000,
  units = "px",
  dpi = 500
)
