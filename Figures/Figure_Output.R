
rm(list=ls())

library(tidyverse)
library(patchwork)
library(ggplot2)
library(ggtext)

################################################################################

# Tanzania
plot_pr <- readRDS("Figures/Tanzania_PoisReg.rds") 
plot_nb <- readRDS("Figures/Tanzania_NegBinReg.rds") 
plot_pmm3 <- readRDS("Figures/Tanzania_PMM3.rds") 
plot_pr_nb_pmm3 <- readRDS("Figures/Tanzania_Comb.rds")

combined_plot <- plot_pr + plot_nb + plot_pmm3 + plot_pr_nb_pmm3 +
  plot_layout(ncol = 2, nrow = 2) +
  plot_annotation(tag_levels = list(c("A", "B", "C", "D"))) &
  theme(plot.tag = element_text(face = "bold", size = 40))

ggsave("Figures/Figure 1.png", combined_plot, width=17, height=19, dpi=900)
ggsave("Figures/Figure 1.eps", combined_plot, device=cairo_ps, width=17, height=19)
ggsave("Figures/Figure 1.tiff", combined_plot, width=17, height=19, dpi=900)

################################################################################

# Microscopic gametocyte measurements
Gambia_pr_nb_pmm2 <- readRDS("Figures/Gambia_Comb.rds")
Cameroon_pr_nb_pmm2 <- readRDS("Figures/Cameroon_Comb.rds")
BurkinaFaso_Stone_pr_nb_pmm3 <- readRDS("Figures/BurkinaFaso_Stone_Comb.rds")

combined_plot <- Gambia_pr_nb_pmm2 + Cameroon_pr_nb_pmm2 + BurkinaFaso_Stone_pr_nb_pmm3 +
  plot_layout(ncol = 3, nrow = 1) +
  plot_annotation(tag_levels = list(c("A", "B", "C"))) &
  theme(plot.tag = element_text(face = "bold", size = 40))

ggsave("Figures/Figure 3.png", combined_plot, width=27, height=10, dpi=900)
ggsave("Figures/Figure 3.eps", combined_plot, device=cairo_ps, width=27, height=10)
ggsave("Figures/Figure 3.tiff", combined_plot, width=27, height=10, dpi=900)

################################################################################

# Molecular gametocyte measurements
BurkinaFaso_Churcher_pr_nb_pmm3 <- readRDS("Figures/BurkinaFaso_Churcher_Comb.rds")
BurkinaFaso_Barry_pr_nb_pmm3 <- readRDS("Figures/BurkinaFaso_Barry_Comb.rds")
Uganda_pr_nb_pmm3 <- readRDS("Figures/Uganda_Comb.rds")

combined_plot <- BurkinaFaso_Churcher_pr_nb_pmm3 + BurkinaFaso_Barry_pr_nb_pmm3 + Uganda_pr_nb_pmm3 +
  plot_layout(ncol = 3, nrow = 1) +
  plot_annotation(tag_levels = list(c("A", "B", "C"))) &
  theme(plot.tag = element_text(face = "bold", size = 40))

ggsave("Figures/Figure 4.png", combined_plot, width=27, height=10, dpi=900)
ggsave("Figures/Figure 4.eps", combined_plot, device=cairo_ps, width=27, height=10)
ggsave("Figures/Figure 4.tiff", combined_plot, width=27, height=10, dpi=900)

################################################################################

# Classification result
data_class <- read.csv("Figures/PMM_class.csv")

# Labels
site_labels <- c("Tanzania" = "<span style='font-size:25pt;'>Tanzania</span><br><span style='font-size:20pt;'>Lin et al. (2026)</span>",
                 "Gambia" = "<span style='font-size:25pt;'>Gambia</span><br><span style='font-size:20pt;'>Stone et al. (2018)</span>",
                 "Cameroon" = "<span style='font-size:25pt;'>Cameroon</span><br><span style='font-size:20pt;'>Stone et al. (2018)</span>",
                 "BF_Churcher" = "<span style='font-size:25pt;'>Burkina Faso</span><br><span style='font-size:20pt;'>Ouédraogo et al. (2009);<br>Churcher et al. (2013)</span>",
                 "BF_Stone" = "<span style='font-size:25pt;'>Burkina Faso</span><br><span style='font-size:20pt;'>Stone et al. (2018)</span>",
                 "BF_Barry" = "<span style='font-size:25pt;'>Burkina Faso</span><br><span style='font-size:20pt;'>Barry et al. (2021)</span>",
                 "Uganda" = "<span style='font-size:25pt;'>Uganda</span><br><span style='font-size:20pt;'>Andolina et al. (2021);<br>Rek et al. (2022)</span>")

# Organize the data
data_long <- data_class %>%
  pivot_longer(cols = -Site, names_to = c("type", "group"), names_pattern = "n(\\d)_(.*)") %>%
  mutate(type=recode(type, "0"="Regular", "1"="Non", "2"="Cryptic"),
         group=recode(group, "all"="Overall", "below"="Below", "above"="Above"),
         type=factor(type, levels = c("Cryptic", "Non", "Regular")),
         group=factor(group, levels = c("Overall", "Below", "Above")),
         Site=factor(Site, levels = rev(c("Tanzania", "Gambia", "Cameroon", "BF_Churcher", "BF_Stone", "BF_Barry", "Uganda")))) %>%
  group_by(Site, group) %>%
  mutate(total=sum(value), pct_raw=value/total*100, pct_round=round(pct_raw)) %>%
  mutate(pct=if_else(type == "Cryptic", 100-sum(pct_round[type %in% c("Non","Regular")]), pct_round)) %>%
  ungroup() %>%
  dplyr::select(-pct_raw, -pct_round) %>%
  mutate(Site_label=factor(site_labels[as.character(Site)], levels=site_labels[levels(Site)]))

# Bar plot
data_overall <- data_long %>% filter(group == "Overall")
plot_overall <- ggplot(data_overall, aes(x=Site_label, y=pct, fill=type)) +
  geom_col(width=.5, color="gray60") +
  coord_flip() +
  scale_fill_manual(name="Transmitter type", 
                    breaks=c("Regular", "Non", "Cryptic"),
                    values=c("lightskyblue2", "darkseagreen1", "darkorange"),
                    labels=c("Regular transmitter", "Non-transmitter", "Cryptic transmitter"))+
  scale_x_discrete(labels=function(x) x) +
  scale_y_continuous(breaks=seq(0,100,20), labels=seq(0,100,20), limits=c(0,100), expand=c(.02,.02)) +
  labs(x=NULL, y="Proportion (%)") +
  theme_bw()+
  theme(axis.title.x=element_text(size=35, margin=margin(t=10)),
        axis.title.y=element_blank(),
        axis.text.x=element_text(color="black", size=25, vjust=0),
        axis.text.y=element_markdown(color="black", size=25),
        legend.position="top",
        legend.direction="horizontal",
        legend.box="horizontal",
        legend.title=element_text(color="black", face="bold", size=28, margin=margin(r=20)),
        legend.text=element_text(color="black", size=28),
        legend.key.spacing.x=unit(1, "cm"),
        panel.grid.major.x=element_blank(),
        panel.grid.major.y=element_blank(),
        panel.grid.minor.x=element_blank(),
        panel.grid.minor.y=element_blank(),
        panel.border=element_rect(linewidth=1.5, fill=NA))
plot_overall

ggsave("Figures/Figure 2.png", plot_overall, width=18, height=12, dpi=900)
ggsave("Figures/Figure 2.eps", plot=plot_overall, device=cairo_ps, width=18, height=12)
ggsave("Figures/Figure 2.tiff", plot_overall, width=18, height=12, dpi=900)

################################################################################

# Odds ratios - forest plot
data_or <- read.csv("Figures/OR_Forest.csv")

site_labels <- c("Tanzania" = "<span style='font-size:25pt;'>Tanzania (N=128)</span><br><span style='font-size:20pt;'>Lin et al. (2026)</span>",
                 "Gambia" = "<span style='font-size:25pt;'>Gambia (N=122)</span><br><span style='font-size:20pt;'>Stone et al. (2018)</span>",
                 "Cameroon" = "<span style='font-size:25pt;'>Cameroon (N=119)</span><br><span style='font-size:20pt;'>Stone et al. (2018)</span>",
                 "BF_Stone" = "<span style='font-size:25pt;'>Burkina Faso (N=84)</span><br><span style='font-size:20pt;'>Stone et al. (2018)</span>",
                 "Uganda" = "<span style='font-size:25pt;'>Uganda (N=22)</span><br><span style='font-size:20pt;'>Andolina et al. (2021);<br>Rek et al. (2022)</span>")

# Organize the data
data_long <- data_or %>%
  pivot_longer(cols=-Site, names_to=c("metric", "type"), names_pattern="(.*)_(.*)") %>%
  pivot_wider(names_from=metric, values_from=value) %>%
  mutate(type=recode(type, "age"="Age", "sex"="Sex"),
         type=factor(type, levels=c("Sex", "Age")),
         Site=factor(Site, levels=rev(c("Tanzania", "Gambia", "Cameroon", "BF_Stone", "Uganda")))) %>%
  mutate(Site_label=factor(site_labels[as.character(Site)], levels=site_labels[levels(Site)]))

# Forest plot
plot_forest <- ggplot(data_long, aes(x=Site_label, y=or, color=type)) +
  geom_hline(yintercept=1, linetype="dashed", linewidth=1.5, color="gray50") +
  geom_point(position=position_dodge(width=.5), size=8, shape=18) +
  geom_errorbar(aes(ymin=lower, ymax=upper), 
                position=position_dodge(width=.5), width=.3, linewidth=3) +
  scale_color_manual(breaks=c("Age", "Sex"),
                     labels=c("Age (per decade)", "Sex (male vs. female)"),
                     values=c("indianred3", "steelblue3")) +
  scale_x_discrete(labels=function(x) x) +
  scale_y_log10(breaks=c(.5, 1, 5, 10)) +
  coord_flip() +
  labs(x=NULL, y="Odds ratio (log scale)", color=NULL) +
  theme_bw() + 
  theme(axis.title.x=element_text(size=35, margin=margin(t=10)),
        axis.title.y=element_blank(),
        axis.text.x=element_text(color="black", size=25, vjust=0),
        axis.text.y = element_markdown(color="black", size=25),
        legend.position="top",
        legend.direction="horizontal",
        legend.box="horizontal",
        legend.box.margin = margin(b = -10),
        legend.title=element_text(color="black", face="bold", size=25, margin=margin(r=20)),
        legend.text=element_text(color="black", size=25),
        legend.key.spacing.x=unit(1, "cm"),
        panel.grid.major.x=element_blank(),
        panel.grid.major.y=element_blank(),
        panel.grid.minor.x=element_blank(),
        panel.grid.minor.y=element_blank(),
        panel.border=element_rect(linewidth=1.5, fill=NA))
plot_forest

ggsave("Figures/Figure 5.png", plot_forest, width=16, height=8, dpi=900)
ggsave("Figures/Figure 5.eps", plot=plot_forest, device=cairo_ps, width=16, height=8)
ggsave("Figures/Figure 5.tiff", plot_forest, width=16, height=8, dpi=900)



