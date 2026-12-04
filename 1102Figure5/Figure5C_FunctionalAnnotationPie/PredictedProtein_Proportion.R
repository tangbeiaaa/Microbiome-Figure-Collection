library(ggplot2)
library(patchwork)
library(scales)

##### 上行：EggNOG #####
# 左饼图数据
df_left_eggnog <- data.frame(
  Category = c("EggNOG", "Other"),
  Percent = c(306258, 326847-306258)/326847
)

# 右饼图数据（一级 KEGG Pathway 占比）
df_right_kegg <- data.frame(
  Pathway = c("Brite Hierarchies", "Cellular Processes", "Environmental Information Processing",
              "Genetic Information Processing", "Human Diseases", "Metabolism",
              "Not Included in Pathway or Brite", "Organismal Systems"),
  Percent = c(0.353028359,0.035938126,0.066991228,0.064629343,0.030237351,0.358821618,0.072336298,0.018017676
  )
)

p_left_eggnog <- ggplot(df_left_eggnog, aes(x="", y=Percent, fill=Category)) +
  geom_bar(stat="identity", width=1, color="white") +
  coord_polar(theta="y") +
  geom_text(aes(label = percent(Percent, accuracy=0.1)),
            position = position_stack(vjust=0.5), size=4) +
  theme_void() +
  scale_fill_manual(values=c("EggNOG"="#1f77b4", "Other"="#ff7f0e"))

p_right_kegg <- ggplot(df_right_kegg, aes(x="", y=Percent, fill=Pathway)) +
  geom_bar(stat="identity", width=1, color="white") +
  coord_polar(theta="y") +
  geom_text(aes(label = percent(Percent, accuracy=0.1)),
            position = position_stack(vjust=0.5), size=3) +
  theme_void() +
  scale_fill_brewer(palette="Set3")

##### 下行：CAZy #####
total_proteins <- 326847
cazy_proteins <- 12573
df_left_cazy <- data.frame(
  Category = c("CAZy", "Other"),
  Count = c(cazy_proteins, total_proteins - cazy_proteins)
)
df_left_cazy$Percent <- df_left_cazy$Count / sum(df_left_cazy$Count)

df_right_cazy <- data.frame(
  Category = c("GH", "GT", "CE", "CBM", "PL", "AA"),
  Count = c(6487, 4749, 502, 1451, 74, 70)
)
df_right_cazy$Percent <- df_right_cazy$Count / sum(df_right_cazy$Count)

p_left_cazy <- ggplot(df_left_cazy, aes(x="", y=Percent, fill=Category)) +
  geom_bar(stat="identity", width=1, color="white") +
  coord_polar(theta="y") +
  geom_text(aes(label = percent(Percent, accuracy=0.1)),
            position = position_stack(vjust=0.5), size=4) +
  theme_void() +
  scale_fill_manual(values=c("CAZy"="#1f77b4", "Other"="#ff7f0e"))

p_right_cazy <- ggplot(df_right_cazy, aes(x="", y=Percent, fill=Category)) +
  geom_bar(stat="identity", width=1, color="white") +
  coord_polar(theta="y") +
  geom_text(aes(label = percent(Percent, accuracy=0.1)),
            position = position_stack(vjust=0.5), size=3) +
  theme_void() +
  scale_fill_brewer(palette="Set3")

##### 四图拼接 #####
(p_left_eggnog + p_right_kegg) / (p_left_cazy + p_right_cazy) +
  plot_layout(widths = c(1,1), heights = c(1,1), guides="collect") & 
  theme(legend.position = "right")
