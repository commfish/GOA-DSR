library(readr)
library(tidyverse)
library(ggthemes)
library(here)

YEAR <- 2026

cbpalette <- c("#009E73", "#0072B2", "#E69F00", "#56B4E9",
               "#D55E00", "#CC79A7", "gold", "black", "grey")

catchlimits_table2026 <- read_csv(here(YEAR, "outputs/2026/catchlimits_table2026.csv"))

catch_table <- catchlimits_table2026 %>% 
  group_by(year) %>% 
  mutate(total.catch = sum(Directed,Incidental,UnreportedDiscard,Research,Recreational,Subsistence, na.rm = T)) %>% 
  select(year, total.catch, OFL, ABC)

catch_table_long <- catch_table %>% 
  rename("Total Catch" = total.catch) %>% 
  pivot_longer(cols = -year)

mu_df <- data.frame("Year" = c(2027,2027),
                    "name" = c("2027 OFL", "2027 maxABC"),
                    "value" = c(568,427))

mu_df$name <- factor(mu_df$name, levels = c("2027 OFL", "2027 maxABC"))

catch_table_long %>% 
  ggplot(aes(x = year, y = value, color = name))+
  geom_point(size = 2)+
  geom_line()+
  geom_point(inherit.aes = F, 
             data = mu_df, 
             aes(x = Year, y = value, color = name),
             size = 3, shape = 8, stroke = 1.5)+
  scale_x_continuous(breaks = seq(1994,2026,4))+
  # scale_color_manual(name = "", values = cbpalette[c(3,6,2,1,8)])+
  scale_color_colorblind(name = "")+
  # scale_fill_manual(values = c("red", "orange"), name = "2027 Management Quantities")+
  labs(x = "Year",
       y = "Total DSR catch and catch guidelines (t) ")+
  theme_bw(base_size = 14)+
  theme(panel.grid = element_blank(),
        legend.position = "top") -> catch_limits_fig


catch_df <- catch_table %>% 
  select(year,total.catch)

ref_df <- catch_table %>% 
  select(-total.catch) %>% 
  pivot_longer(-year)

catch_df %>% 
  ggplot(aes(x = year, y = total.catch)) +
  geom_col(aes(fill = "Total Catch"), color = NA) +  # remove color aes, no outline
  # geom_point(data = ref_df, aes(y = value, colour = name)) +
  geom_point(inherit.aes = FALSE,
             data = mu_df,
             aes(x = Year, y = value, color = name),
             size = 3, shape = 17, stroke = 1.5) +
  geom_segment(data = ref_df, 
               aes(x = year - 0.4, xend = year + 0.4,
                   y = value, yend = value,
                   colour = name),
               linewidth = 1.2)+
  scale_x_continuous(breaks = seq(1994, 2026, 4)) +
  scale_color_manual(name = "", 
                     values = c("Total Catch" = "grey",
                                "OFL"         = cbpalette[3],
                                "ABC"         = cbpalette[1],
                                "2027 OFL"    = cbpalette[2],
                                "2027 maxABC" = cbpalette[8])) +
  scale_fill_manual(name = "",
                    values = c("Total Catch" = "grey")) +
  labs(x = "Year",
       y = "Total DSR catch and catch guidelines (t)") +
  theme_bw(base_size = 14) +
  theme(panel.grid = element_blank(),
        legend.position = "top") -> catch_limits_fig

catch_limits_fig

ggsave(catch_limits_fig,
       filename = here(paste0(YEAR, "figures/2026/catchlimits_fig_2026_awl.png")),
       width = 7, height = 5, units = "in", bg = "white", dpi = 300)
