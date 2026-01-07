rm(list = ls())
options(stringsAsFactors = FALSE)

library(dplyr)
library(ggplot2)
library(scales)
library(tidyr)

# 1. 相对路径

Data_TISCH <- read.csv("data/TISCH_SEC61G_heatmap.csv", header = TRUE)

# 2. 重命名列
colnames(Data_TISCH) <- c("Cells", "Samples", "Value")

# 3. 补全所有 Cell × Sample 组合，确保完整网格（即使原始数据中缺失）
Data_TISCH <- Data_TISCH %>%
  complete(Cells, Samples, fill = list(Value = 0))

# 4. 设置表达值格式
Data_TISCH$Value <- as.numeric(as.character(Data_TISCH$Value))

# 关键修改：将超过5.0的值截断为5.0
Data_TISCH$FillValue <- ifelse(Data_TISCH$Value > 5.0, 5.0, Data_TISCH$Value)

# 5. 生成文本标签数据
Data_TISCH_text <- Data_TISCH
Data_TISCH_text$Value_label <- ifelse(
  Data_TISCH_text$Value == 0,
  "",  # 空值不显示 0
  format(round(Data_TISCH_text$Value, 1), nsmall = 1)
)

# 6. 确保因子顺序
Data_TISCH$Cells <- factor(Data_TISCH$Cells)
Data_TISCH$Samples <- factor(Data_TISCH$Samples, levels = rev(unique(Data_TISCH$Samples)))
Data_TISCH_text$Cells <- Data_TISCH$Cells
Data_TISCH_text$Samples <- Data_TISCH$Samples

# 7. 自动调节文本字号和图尺寸
n_cells <- nlevels(Data_TISCH$Cells)
n_samples <- nlevels(Data_TISCH$Samples)

text_size <- if (n_cells > 100) {
  1.0
} else if (n_cells > 70) {
  1.5
} else if (n_cells > 40) {
  2.5
} else {
  3.0
}

cell_width <- if (n_cells > 100) {
  0.2
} else {
  0.25
}
plot_width <- max(8, n_cells * cell_width)
plot_height <- max(10, n_samples * 0.25)

# 8. 绘图：固定颜色范围为 0–5，统一颜色逻辑
Heatmap <- ggplot(Data_TISCH, aes(x = Cells, y = Samples)) +
  # 关键修改：使用截断后的FillValue代替原始Value
  geom_tile(aes(fill = FillValue), color = "black", linewidth = 0.3) +
  
  geom_text(
    data = subset(Data_TISCH_text, Value > 0),  # 只显示非零表达值
    aes(label = Value_label),
    size = text_size * 0.7,
    color = "black"
  ) +
  
  scale_fill_gradientn(
    colors = c("white", "#36c9a4", "#ffd166", "#e83f5e"),
    values = rescale(c(0, 1.25, 2.5, 3.75, 5)),
    limits = c(0, 5),  # 固定颜色范围0-5
    na.value = "white",
    name = bquote("log"[2]~"(TPM+1)"),
    guide = guide_colorbar(
      title.position = "right",
      barwidth = unit(0.5, "cm"),
      barheight = unit(5, "cm"),
      title.hjust = 0.5,
      frame.colour = "black",
      ticks.colour = "black",
      direction = "vertical"
    )
  ) +
  
  scale_x_discrete(expand = expansion(0)) +
  scale_y_discrete(expand = expansion(0)) +
  
  labs(
    title = "Single-cell expression of SEC61G across pan-cancer datasets",
    x = "Cell Types",
    y = "Dataset"
  ) +
  
  theme_minimal(base_size = 10) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14, margin = margin(b = 8)),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6, face = "bold"),
    axis.text.y = element_text(size = 5, hjust = 1, face = "bold"),
    axis.title = element_text(size = 11, face = "bold"),
    axis.line = element_blank(),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.justification = "top",
    legend.box.just = "left",
    legend.title = element_text(size = 9, margin = margin(l = 5, r = 5), angle = 90, hjust = 0.5),
    legend.text = element_text(size = 8),
    plot.margin = margin(10, 15, 10, 10),
    panel.border = element_rect(fill = NA, color = "black", linewidth = 0.3)
  )

# 9. 保存图片 (修改保存路径到 results 文件夹)
ggsave(
  "results/SEC61G_Expression_Heatmap.png", # <--- 改这里！存到 results/ 里面
  plot = Heatmap,
  width = plot_width,
  height = plot_height,
  dpi = 600,
  bg = "white",
  limitsize = FALSE
)

# 10. 显示图
print(Heatmap)