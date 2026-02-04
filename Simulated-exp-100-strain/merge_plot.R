library(tidyverse)
library(scales)

# 1. 读取四个数据文件并添加分组标识
conditions <- c("1% reference divergence", "0.5% reference divergence", "0.1% reference divergence", "0.05% reference divergence")
file_paths <- c("res_vp_strain100_1p.csv", "res_vp_strain100_0.5p.csv", "res_vp_strain100_0.1p.csv", "res_vp_strain100_0.05p.csv") # 替换为实际路径

processed_data <- map2_dfr(
  .x = file_paths,
  .y = conditions,
  ~ {
    if (file.exists(.x)) {
      read_csv(.x) %>% 
        mutate(Condition = .y)  # 正确添加Condition列
    } else {
      stop(paste("文件不存在:", .x))  # 确保路径正确
    }
  }
) %>% 
  pivot_longer(
    cols = c(Recall, Precision, `F1-score`),
    names_to = "Metric",
    values_to = "Value"
  ) %>% 
  mutate(
    Metric = factor(Metric, levels = c("Recall", "Precision", "F1-score")),
    Tools = fct_rev(factor(Tools, levels = c("AccuSNV", "GATK", "SAMtools", "BactSNP", "VarScan", "Snippy")))
  )

processed_data <- processed_data %>%
  mutate(Species = paste0("*", Species, "*"))

# 3. 关键修正：计算平均值时必须包含Condition分组
avg_data <- processed_data %>% 
  group_by(Condition, Tools, Metric) %>%  # 确保三个分组变量
  summarise(Mean = mean(Value), .groups = "drop")

normal_labels <- avg_data %>% 
  filter(!(Condition == "0.05% reference divergence" & Metric == "Precision" & Tools == "GATK"))

normal_labels <- normal_labels %>% 
  filter(!(Condition == "0.1% reference divergence" & Metric == "Precision" & Tools == "GATK"))


# ---- 图形参数 ----
tool_colors <- c(
    "BactSNP" = "#999999",
    "GATK" = "#E69F00",
    "SAMtools" = "#56B4E9",
    "VarScan" = "#009E73",
    "Snippy" = "#0072B2",
    "AccuSNV" = "#9467BD"
)
species_shapes <- c(21, 24, 22, 3, 7, 8)

# ---- 最终图形 ----
v100p <- ggplot() +
    geom_col(data = avg_data,
             aes(x = Tools, y = Mean, fill = Tools),
             width = 0.7) +
    geom_col(data = avg_data %>% filter(Tools == "AccuSNV"),
         aes(x = Tools, y = Mean),
         width = 0.7,
         color = "black",  # 加外框
         fill = tool_colors["AccuSNV"],
         linewidth = 1) +
    geom_text(data = normal_labels,
              aes(x = Tools, y = Mean, 
                  label = sprintf("%.4f", Mean)),  # 保留三位小数
              position = position_dodge(width = 0.7),
              hjust = -1.5,  # 水平调整位置
              size = 3.5,     # 字体大小
              color = "black",
	      fontface = "bold") +
    geom_point(data = processed_data,
               aes(x = Tools, y = Value, shape = Species),
               position = position_dodge(width = 0.7),
               size = 2.5,
               color = "black",
               fill = "white",alpha=0.8) +
    
    facet_grid(Metric ~ Condition, switch = "y") +  # 关键修改：添加Condition分面 +
    
    scale_y_continuous(
        breaks = seq(0, 1, 0.2),
        limits = c(0, 1.3), # raw (0,1.15)
        expand = expansion(mult = c(0, 0.05))
    ) +
    
    scale_fill_manual(values = tool_colors) +
    scale_shape_manual(values = species_shapes) +
    
    coord_flip() +
    labs(x = NULL, y = "Score") +
    theme_minimal(base_size = 12) +
    theme(
        axis.text.y = element_blank(),
        axis.title.x = element_text(face = "bold"),
	
        #panel.grid.major.x = element_line(color = "grey90"),
	#panel.grid.major = element_line(color = "grey80"),
	panel.grid.major.x = element_blank(),  # 修改这一行，去掉主要水平网格线
    	panel.grid.minor.x = element_blank(),  # 添加这一行，去掉次要水平网格线
    	panel.grid.major.y = element_blank(),  # 添加这一行，去掉主要垂直网格线
    	panel.grid.minor.y = element_blank(),  # 添加这一行，去掉次要垂直网格线
	#panel.border = element_rect(color = "black", fill = NA, size = 0.6), 
	axis.line.x = element_line(color = "black", size = 0.5),  # 添加x轴线
    	axis.line.y = element_line(color = "black", size = 0.5),  # 添加y轴线
    	axis.ticks.x = element_line(color = "black", size = 0.5),  # 添加x轴刻度线
    	#axis.ticks.y = element_line(color = "black", size = 0.5),  # 添加y轴刻度线 (修正)
    	axis.ticks.length = unit(0.2, "cm"),  # 设置刻度线长度
        strip.text.y.left = element_text(
            angle = 0, 
            face = "bold",
            hjust = 1,
            size=12,
            margin = margin(0, 10, 0, 0)
        ),
        strip.placement = "outside",
        legend.position = "bottom",
        legend.box = "vertical",
        legend.title = element_text(size = 12, face = "bold"),
        #legend.text = element_text(size = 11),
        panel.spacing = unit(1.5, "lines"),
	legend.text = ggtext::element_markdown(size = 11),
    ) +
    # 新增图例顺序控制（关键修改） 
    guides(
        fill = guide_legend(order = 1),  # Tools图例在上方
        shape = guide_legend(order = 2)  # Species图例在下方
    ) +
    scale_y_continuous(
        trans = scales::trans_new(
            name = "near_one_log",
            transform = function(x) -log10(1.0001 - x),
            inverse = function(x) 1 - 10^(-x)
        ),
        limits = c(0, 1),
        breaks = c(0.001,  0.9,0.995,0.999, 1),
        #expand = c(0.02, 0.02),
        labels = scales::label_number(accuracy = 0.001)
    ) + scale_fill_manual(
    values = tool_colors,
    breaks = c("AccuSNV", "GATK", "SAMtools", "BactSNP", "VarScan", "Snippy")  # 控制图例顺序
) +
  
  # 特殊调整的文本标签（精准定位）
  geom_text(
    data = avg_data %>% 
      filter(Condition == "0.1% reference divergence", Metric == "Precision", Tools == "GATK"),
    aes(x = Tools, y = Mean, label = sprintf("%.4f", Mean)),
    position = position_dodge(width = 0.7),
    hjust = -0.1,  # 向左调整
    size = 3.5,  # 可选：突出显示
    fontface = "bold"
  ) +
  
  # 特殊调整的文本标签（精准定位）
  geom_text(
    data = avg_data %>% 
      filter(Condition == "0.05% reference divergence", Metric == "Precision", Tools == "GATK"),
    aes(x = Tools, y = Mean, label = sprintf("%.4f", Mean)),
    position = position_dodge(width = 0.7),
    hjust = -0.2,  # 向左调整
    size = 3.5,  # 可选：突出显示
    fontface = "bold"
  )+
  # 特殊调整的文本标签（精准定位）
  geom_text(
    data = avg_data %>% 
      filter( Metric == "Precision", Tools == "AccuSNV"),
    aes(x = Tools, y = Mean, label = sprintf("%.1f", Mean)),
    position = position_dodge(width = 0.7),
    hjust = -0.33,  # 向左调整
    size = 3.5,  # 可选：突出显示
    fontface = "bold"
  )+
   # 特殊调整的文本标签（精准定位）
  geom_text(
    data = avg_data %>% 
      filter( Metric == "Precision", Tools == "BactSNP"),
    aes(x = Tools, y = Mean, label = sprintf("%.1f", Mean)),
    position = position_dodge(width = 0.7),
    hjust = -0.33,  # 向左调整
    size = 3.5,  # 可选：突出显示
    fontface = "bold"
  )+
  theme(
    # 控制条件分面标题（列分面）
    strip.text.x = element_text(
      face = "bold",        # 加粗
      size = 13,            # 字体大小
      margin = margin(0, 0, 5, 0) # 调整标题间距（上右下左）
  
      
    ))

#+ ggtitle("Reference divergence")

# 保存图片

save_plot <- function(plot, filename, width_cm, height_cm) {
  ggsave(
    filename = filename,
    plot = plot,
    device = "png",
    dpi = 600,  # 设置DPI为400
    units = "cm",
    width = width_cm,    # 根据5个组合图横向排列计算总宽度
    height = height_cm,  # 保持与单图比例一致
    
    bg = "white"
  )
}
# compression = "lzw",
# 计算最佳尺寸（基于单图比例）
single_plot_width <- 10   # 单个组合图的基准宽度（单位：cm）
single_plot_height <- 14  # 单个组合图的基准高度（单位：cm）

# 横向排列5个子图的推荐尺寸
final_width <- 35 # 5个图宽度 + 紧凑排列系数
final_height <- 20   # 保持高度余量

# 执行保存
save_plot(
  v100p,
  filename = "vp_strain100_merge_Dec_revision.jpg",
  width_cm = final_width,
  height_cm = final_height
)
