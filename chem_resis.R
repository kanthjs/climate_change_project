# STEP 1: โหลด Library และเตรียมโฟลเดอร์ ####

#install.packages(c("tidyverse", "readxl", "drc")) # เอา # ออกถ้ายังไม่เคยติดตั้ง
library(tidyverse)
library(readxl)
library(drc)

# สร้างโฟลเดอร์ fig สำหรับเก็บรูปภาพ (ถ้ายังไม่มี)
dir.create("fig", showWarnings = FALSE)

# STEP 2: สร้างฟังก์ชัน (Functions) สำหรับการวิเคราะห์ ####

# 2.1 ฟังก์ชันสร้าง Heatmap
create_heatmap <- function(df, title_name, save_filename) {
  df_long <- df %>%
    pivot_longer(cols = c("1", "10", "50", "100", "500", "1000"), 
                 names_to = "Concentration", 
                 values_to = "Growth") %>%
    mutate(Concentration = factor(Concentration, levels = c("1", "10", "50", "100", "500", "1000")))
  
  p <- ggplot(df_long, aes(x = Concentration, y = Isolate, fill = factor(Growth))) +
    geom_tile(color = "white") +
    scale_fill_manual(values = c("0" = "#ebedf0", "1" = "#216e39"), 
                      labels = c("No Growth", "Growth"), name = "Result") +
    labs(title = title_name, x = "Concentration (mg./L)", y = "Isolate") +
    theme_bw() + 
    theme(
      plot.title = element_text(hjust = 0.5),
      panel.grid.major = element_blank(),     
      panel.grid.minor = element_blank(),     
      axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
      axis.text.y = element_text(color = "black"),
      legend.position = c(0.85, 0.90),
      legend.title = element_blank(),  
      legend.background = element_rect(color = "lightgray", linewidth = 0.5),
      legend.key.size = unit(0.5, "cm")
    )
  
  ggsave(filename = save_filename, plot = p, width = 8, height = 6, dpi = 300)
  return(p)
}

# 2.2 ฟังก์ชันช่วยคำนวณค่า MIC
get_mic <- function(row) {
  concs <- c("1", "10", "50", "100", "500", "1000")
  for (c in concs) {
    if (row[c] == 0) return(as.numeric(c))
  }
  return(2000) # กรณีโตทุกความเข้มข้น
}

# 2.3 ฟังก์ชันสร้าง Bar Chart สำหรับ MIC
create_mic_barchart <- function(df, title_name, save_filename) {
  df_mic <- df %>%
    rowwise() %>%
    mutate(MIC = get_mic(cur_data())) %>%
    ungroup() %>%
    mutate(Isolate = fct_reorder(Isolate, MIC, .desc = TRUE))
  
  phenotype_colors <- c("HR" = "#d73027", "MR" = "#4682B4", "WR" = "#FFA500", "S" = "#91bfdb")
  
  p <- ggplot(df_mic, aes(x = Isolate, y = MIC, fill = Phenotype)) +
    geom_bar(stat = "identity", width = 0.7) +
    scale_y_log10(
      limits = c(1, 1000), 
      breaks = c(1, 10, 50, 100, 500, 1000),
      expand = expansion(mult = c(0, 0.1))
    ) + 
    scale_fill_manual(values = phenotype_colors) + 
    labs(title = title_name, x = "Isolate", y = "MIC (mg./L)") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
  
  ggsave(filename = save_filename, plot = p, width = 10, height = 6, dpi = 300)
  return(p)
}

# 2.4 ฟังก์ชันคำนวณ EC50 และสร้างกราฟ Dose-Response Curve ####
create_ec50_analysis <- function(df_conc, pathogen_name, save_prefix) {
  # 1. แปลง Data เป็น Long format
  df_long <- df_conc %>%
    pivot_longer(cols = -isolate, 
                 names_to = "concentration", 
                 values_to = "growth") %>%
    mutate(concentration = as.numeric(gsub("ppm", "", concentration)))
  
  # 2. สร้าง Model
  drc_model <- drm(growth ~ concentration, 
                   curveid = isolate, 
                   data = df_long, 
                   fct = LL.4(names = c("Slope", "Lower Limit", "Upper Limit", "EC50")))
  
  # 3. สร้างกราฟ ggplot #####
  p <- ggplot(df_long, aes(x = concentration, y = growth, color = isolate, group = isolate)) +
    geom_point(size = 3, alpha = 0.8) +
    stat_smooth(method = "drm", method.args = list(fct = LL.4()), se = FALSE, linewidth = 1) +
    scale_x_continuous(trans = "pseudo_log", breaks = c(0, 1, 10, 50, 100, 500, 1000)) +
    labs(title = paste("Dose-Response Curves for", pathogen_name),
         x = "Chemical Concentration (ppm)",
         y = "Mycelial Growth (cm.)") +
    theme_minimal(base_size = 14) +
    theme(legend.position = "right")
  
  # บันทึกกราฟ
  ggsave(filename = paste0("fig/drc_", save_prefix, ".png"), plot = p, width = 8, height = 6, dpi = 300)
  
  # 4. คำนวณ EC50 และทำความสะอาดข้อมูล
  suppressWarnings({
    ec50_results <- ED(drc_model, 50, interval = "delta", display = FALSE)
  })
  
  ec50_df <- as.data.frame(ec50_results)
  ec50_df$Isolate <- gsub("e:|:50", "", rownames(ec50_df))
  
  clean_ec50 <- ec50_df %>%
    dplyr::select(Isolate, Estimate, `Std. Error`) %>%
    dplyr::rename(EC50 = Estimate, Std_Error = `Std. Error`) %>%
    dplyr::filter(EC50 <= 1000) %>% 
    dplyr::arrange(EC50)
  
  # บันทึกเป็น CSV
  write.csv(clean_ec50, paste0("Cleaned_EC50_", save_prefix, ".csv"), row.names = FALSE)
  
  return(list(plot = p, ec50_data = clean_ec50))
}


# STEP 3: นำเข้าข้อมูล (Data Import) #####

base_path <- "F:\\OneDrive\\_NEW\\01_RESEARCH\\Data\\"

# 3.1 ข้อมูลสำหรับ Heatmap & MIC
bipo_df <- read.csv(paste0(base_path, "bipolaris_vs_carbendazim_resistance_data.csv"), check.names = FALSE)
pyri_df <- read.csv(paste0(base_path, "pyri_vs_tricyclazole_resistance_data.csv"), check.names = FALSE)
rhi_df <- read.csv(paste0(base_path, "rhi_tricyclazole_resistance_data.csv"), check.names = FALSE)

# 3.2 ข้อมูลสำหรับ EC50 (Dose-Response)
file_path_excel <- "pathogens_vs_chem_conc.xlsx"
bipo_conc_df <- read_excel(paste0(base_path, file_path_excel), sheet = "bipo")
pyri_conc_df <- read_excel(paste0(base_path, file_path_excel), sheet = "pyri")
rhiz_conc_df <- read_excel(paste0(base_path, file_path_excel), sheet = "rhiz")


# STEP 4: สั่งรันสร้างกราฟ Heatmap และ MIC Bar Chart

# --- Rhizoctonia ---
hm_rhi <- create_heatmap(rhi_df, "Rhizoctonia vs Tricyclazole Resistance Heatmap", "fig/hm_rhi_vs_tri.png")
mic_rhi <- create_mic_barchart(rhi_df, "MIC of Tricyclazole against Rhizoctonia", "fig/mic_rhi_vs_tri.png")

# --- Bipolaris oryzae ---
hm_bipo <- create_heatmap(bipo_df, "Bipolaris oryzae vs Carbendazim Resistance Heatmap", "fig/hm_bipo_vs_carb.png")
mic_bipo <- create_mic_barchart(bipo_df, "MIC of Carbendazim against Bipolaris oryzae", "fig/mic_bipo_vs_carb.png")

# --- Pyricularia oryzae ---
hm_pyri <- create_heatmap(pyri_df, "Pyricularia oryzae vs Tricyclazole Resistance Heatmap", "fig/hm_pyri_vs_tri.png")
mic_pyri <- create_mic_barchart(pyri_df, "MIC of Tricyclazole against Pyricularia oryzae", "fig/mic_pyri_vs_tri.png")


# ==========================================
# STEP 5: สั่งรันวิเคราะห์ค่า EC50 และ Dose-Response Curves
# ==========================================

# รันฟังก์ชันเดียว จะได้ทั้งกราฟสวยงาม เซฟลงโฟลเดอร์ fig/ และได้ไฟล์ CSV ตาราง EC50 ออกมาให้เลย
ec50_bipo_results <- create_ec50_analysis(bipo_conc_df, "Bipolaris Isolates", "bipo")

ec50_pyri_results <- create_ec50_analysis(pyri_conc_df, "Pyricularia Isolates", "pyri")

ec50_rhiz_results <- create_ec50_analysis(rhiz_conc_df, "Rhizoctonia Isolates", "rhiz")

# หากต้องการดูตารางผลลัพธ์ใน Console สามารถใช้คำสั่ง:
# print(ec50_bipo_results$ec50_data)
# print(ec50_bipo_results$plot)