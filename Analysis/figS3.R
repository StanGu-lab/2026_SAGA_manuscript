library(data.table)
library(dplyr)
library(tibble)
library(forcats)
library(ggplot2)
library(patchwork)


#########------------------------------------------------------------------------------------------------#########
#########----------------------Pairwise correlation of gene-level Wald statistics------------------------#########
#########------------------------------------------------------------------------------------------------#########
path <- "/Users/dwang20/OneDrive - Inside MD Anderson/20240719_Hok_RNAseq_crispr_screen/Hok_rnaseq_cripsr/"
#df_tada2b <- fread(paste0(path, "/OVCAR3_DE/TADA2B_KO_vs_control.csv"))%>% select(V1,stat)
#df_tada1<-fread(paste0(path, "/OVCAR3_DE/TADA1_KO_vs_control.csv"))%>% select(V1,stat)
#df_taf5l<-fread(paste0(path, "/OVCAR3_DE/TAF5L_KO_vs_control.csv"))%>% select(V1,stat)

df_tada2b <- fread(paste0(path, "/HGS2_DE/Tada2b_KO_vs_control.csv"))%>% select(V1,stat)
df_tada1<-fread(paste0(path, "/HGS2_DE/Tada1_KO_vs_control.csv"))%>% select(V1,stat)
df_taf5l<-fread(paste0(path, "/HGS2_DE/Taf5l_KO_vs_control.csv"))%>% select(V1,stat)

df_merged <- df_tada2b %>% 
  rename(Tada2b = stat) %>%
  full_join(df_tada1 %>% rename(Tada1 = stat), by = "V1") %>%
  full_join(df_taf5l %>% rename(Taf5l = stat), by = "V1")

stat_matrix <- df_merged %>% 
  select(Tada2b, Tada1, Taf5l) %>%
  na.omit()


my_scatter <- function(data, mapping, ...) {
  ggplot(data = data, mapping = mapping) +
    geom_point(size = 0.3, color = "#34495E") +
    geom_smooth(method = "lm", color = "#E74C3C", 
                fill = "#E74C3C", alpha = 0.2, size = 0.5)
}

# Build base plot with default diagonal
p <- ggpairs(stat_matrix,
             title = "Pairwise correlation of gene-level Wald statistics across \n Tada2b, Tada1, and Taf5l knockouts (HGS2)",
             upper = list(continuous = wrap("cor", method = "pearson", size = 4)),
             lower = list(continuous = my_scatter),
             diag = list(continuous = wrap("densityDiag", alpha = 0.6))
) +
  #theme_classic()+
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
        strip.background = element_rect(fill = "white", color = "black"),
        #element_blank(),
        strip.text = element_text(face = "bold", size = 10),
        axis.text.x = element_text(size = 9),           
        axis.text.y = element_text(size = 9))

# Replace diagonal panel fills one by one
diag_colors <- c("#F09595", "#A9ACA9", "#F7D488")
for (j in 1:3) {
  p[j, j] <- p[j, j] + 
    geom_density(aes(fill = NULL), fill = diag_colors[j], 
                 color = "black", size = 0.3)
}

p




