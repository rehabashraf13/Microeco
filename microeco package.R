## ===== 0) المكتبات =====
suppressPackageStartupMessages({
  library(phyloseq)
  library(ape)
  library(microeco)
  library(dplyr)
  library(tibble)
})

## ===== 1) قراءة الملفات =====
sample   <- read.csv("D:/Bioinformatics/master data res 2/basic_files/physiochemical editk1.csv",
                     row.names = 1, check.names = FALSE)
otu      <- read.csv("D:/Bioinformatics/master data res 2/basic_files/clean_otu_table.csv",
                     row.names = 1, check.names = FALSE)
taxonomy <- read.csv("D:/Bioinformatics/master data res 2/basic_files/clean_tax_table.csv",
                     row.names = 1, check.names = FALSE)
phylo_tree_16S <- read.tree("D:/Bioinformatics/master data res1//basic_files/phylo_tree (2).tre")

## ===== 2) تكوين phyloseq =====
otu_ps <- otu_table(as.matrix(otu), taxa_are_rows = TRUE)
tax_ps <- tax_table(as.matrix(taxonomy))
sam_ps <- sample_data(sample)
physeq <- phyloseq(otu_ps, tax_ps, sam_ps, phylo_tree_16S)

## ===== 3) فلترة Eukaryota + إزالة chloroplast/mitochondria =====
# بعض الجداول فيها بادئة d__/k__... ننضّفها قبل الفلترة
dom <- as.character(tax_table(physeq)[, "Domain"])
dom <- sub("^d__|^k__", "", dom)
keep_euk <- dom == "Eukaryota"

# اشطب أي صف يحتوي على mitochondria/chloroplast في أي رتبة
is_bad <- apply(tax_table(physeq), 1, function(x){
  any(grepl("mitochondria|chloroplast", x, ignore.case = TRUE))
})

physeq <- prune_taxa( taxa_names(physeq)[keep_euk & !is_bad], physeq )

## (اختياري) شيل الـ taxa اللي مجموعها صفر بعد الفلترة
physeq <- prune_taxa( taxa_sums(physeq) > 0, physeq )

## ===== 4) (اختياري تمامًا) تحويل للـ Relative Abundance بدل rarefaction =====
# علشان تتجنبي الـ rarefaction وفي نفس الوقت تعملي تطبيع للعمق
physeq_rel <- transform_sample_counts(physeq, function(x) x / sum(x))
# لو عايزة تكمّلي على القراءات الخام، استخدمي physeq بداله في السطور الجاية

## ===== 5) تجهيز جداول microeco بدون rarefy =====
ps <- physeq_rel   # <-- استبدليه بـ physeq لو عايزة counts خام

otu_df <- as(otu_table(ps), "matrix")
if (!taxa_are_rows(otu_table(ps))) otu_df <- t(otu_df)
otu_df <- as.data.frame(otu_df, stringsAsFactors = FALSE, check.names = FALSE)

tax_df <- as(tax_table(ps), "matrix") %>% 
  as.data.frame(stringsAsFactors = FALSE, check.names = FALSE)

sam_df <- as(sample_data(ps), "data.frame")

## توحيد الأسماء بين الثلاثة
common_taxa    <- intersect(rownames(otu_df), rownames(tax_df))
common_samples <- intersect(colnames(otu_df), rownames(sam_df))
otu_df <- otu_df[common_taxa, common_samples, drop = FALSE]
tax_df <- tax_df[common_taxa, , drop = FALSE]
sam_df <- sam_df[common_samples, , drop = FALSE]

## مزامنة الشجرة مع الـ taxa بعد القصّ (لو وجدت)
phylo_obj <- phy_tree(ps)
if (!is.null(phylo_obj)) {
  keep_tips <- intersect(phylo_obj$tip.label, rownames(otu_df))
  phylo_obj <- ape::keep.tip(phylo_obj, keep_tips)
  # إعادة القصّ على حسب الشجرة بعد التحديث
  common_taxa2 <- intersect(rownames(otu_df), phylo_obj$tip.label)
  otu_df <- otu_df[common_taxa2, , drop = FALSE]
  tax_df <- tax_df[common_taxa2, , drop = FALSE]
}

## حماية إضافية: إزالة أي taxa مجموعها صفر الآن
otu_df <- otu_df[rowSums(otu_df) > 0, , drop = FALSE]
tax_df <- tax_df[rownames(otu_df), , drop = FALSE]

## ===== 6) تأكيدات (لازم كلها TRUE) =====
print(all(rownames(otu_df) %in% rownames(tax_df)))
print(all(colnames(otu_df) %in% rownames(sam_df)))
if (!is.null(phylo_obj)) print(all(phylo_obj$tip.label %in% rownames(otu_df)))

## ===== 7) بناء microeco::microtable بدون rarefaction =====
mt <- microtable$new(
  otu_table    = otu_df,     # rows = taxa, cols = samples
  tax_table    = tax_df,
  sample_table = sam_df,
  phylo_tree   = phylo_obj
)

mt



#################################
#1.Composition-based class
#trans_abund class
# create trans_abund object
# select top 8 abundant Phyla.
t1 <- trans_abund$new(dataset = mt, taxrank = "Phylum", ntaxa = 12)
t1$plot_bar(others_color = "grey70", facet = "WWTP", xtext_keep = FALSE, legend_text_italic = FALSE)
# خزّني الرسم المعدل في متغيّر
  unique(t1$data_abund$Phylum)
  colnames(mt$tax_table)
  colnames(t1$data_abund)
  unique(t1$data_abund$Taxonomy)
  
  library(ggplot2)
  suppressMessages(
    p <- t1$plot_bar(
      facet = "WWTP",
      others_color = "grey70",
      xtext_keep = TRUE,
      legend_text_italic = FALSE
    ) +
      scale_fill_manual(
        values = c(
          "?"              = "#bdbdbd",   # رمادي فاتح للتصنيفات غير المعروفة
          "Alveolata"      = "#1b9e77",   # أخضر زمردي
          "Amoebozoa"      = "#d95f02",   # برتقالي غامق
          "Apusozoa"       = "#7570b3",   # بنفسجي هادئ
          "Archaeplastida" = "#e7298a",   # وردي غامق
          "Eukaryota_X"    = "#66a61e",   # أخضر عشبي
          "Excavata"       = "#e6ab02",   # أصفر ذهبي
          "Hacrobia"       = "#a6761d",   # بني ترابي
          "Opisthokonta"   = "#666666",   # رمادي داكن أنيق
          "Rhizaria"       = "#1f78b4",   # أزرق بحري
          "Stramenopiles"  = "#b2df8a",   # أخضر فاتح باهت
          "Others"         = "#cccccc"    # رمادي محايد
        )
    
      ) +
      theme(
        axis.text.x = element_text(angle = 90, hjust = 1, size = 10),
        text = element_text(size = 18),
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 16),
        strip.text = element_text(size = 16),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 16)
      )
  )
  
 p 
  # حفظ الصورة النهائية
  ggsave("D:/Bioinformatics/master data res 2/WWTPPHYLUM.png",
         plot = p, width = 20, height = 10, units = "in", dpi = 300)
##2.
  # The groupmean parameter can be used to obtain the group-mean barplot.
  t1 <- trans_abund$new(dataset = mt, taxrank = "Phylum", ntaxa = 10, groupmean = "Stage")
  g1 <- t1$plot_bar(others_color = "grey70", legend_text_italic = FALSE)
  g1 + theme_classic() + theme(axis.title.y = element_text(size = 18))
  library(ggplot2)
  
  # 1. إنشاء الكائن t1 باستخدام Phylum وتحليل المتوسط حسب Stage
  t1 <- trans_abund$new(dataset = mt, taxrank = "Phylum", ntaxa = 10, groupmean = "Stage")
  
  # 2. حفظ الرسم في متغير g1
  g1 <- t1$plot_bar(others_color = "grey70", legend_text_italic = FALSE)
  
  # 3. تخصيص الألوان المتناسقة
  g1 <- g1 +
    scale_fill_manual(
      values = c(
        "?"              = "#999999",   # رمادي فاتح
        "Alveolata"      = "#E41A1C",   # أحمر
        "Amoebozoa"      = "#377EB8",   # أزرق
        "Apusozoa"       = "#4DAF4A",   # أخضر
        "Archaeplastida" = "#984EA3",   # بنفسجي
        "Eukaryota_X"    = "#FF7F00",   # برتقالي
        "Excavata"       = "#FFFF33",   # أصفر
        "Hacrobia"       = "#A65628",   # بني
        "Opisthokonta"   = "#F781BF",   # وردي
        "Rhizaria"       = "#66C2A5",   # أخضر مائي
        "Stramenopiles"  = "#A6CEE3",   # أزرق فاتح
        "Others"         = "#000000"    # أسود
      )
   
  
    ) +
    theme_classic() +  # تنسيق أنيق
    theme(
      axis.title.y = element_text(size = 18),
      axis.text.x = element_text(size = 12, angle = 45, hjust = 1),
      axis.text.y = element_text(size = 15),
      legend.text = element_text(size = 15),
      legend.title = element_text(size = 14),
      strip.text = element_text(size = 14),
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5)
    ) +
    labs(
      title = "Relative Abundance of Top 10 Phyla Across Treatment Stages",
      y = "Relative abundance (%)",
      x = "Stage"
    )
  print(g1)
  ggsave("D:/Bioinformatics/master data res 2/barplot_final_stage_mean_custom_colors.png",
         plot = g1, width = 14, height = 8, units = "in", dpi = 300)
##################### 
#2.ven  
  
   # merge samples as one community for each group
  tmp <- mt$merge_samples("Stage")
  # tmp is a new microtable object
  # create trans_venn object
  t1 <- trans_venn$new(tmp, ratio = NULL)
  t1$plot_venn()  
  v <- t1$plot_venn()
  
  ggsave("D:/Bioinformatics/master data res 2/Stage_by_season.png",
         plot = v, width = 8, height = 6, units = "in", dpi = 300)
  
  # create venn plot with more information
  t1 <- trans_venn$new(tmp, ratio = "seqratio")
  t1$plot_venn()
  v <- t1$plot_venn()
  v <- v +
    theme(
      text = element_text(size = 8),         # حجم النص العام
      plot.title = element_text(size = 10),
      legend.text = element_text(size = 8),
      legend.title = element_text(size = 9)
    )
  ggsave("D:/Bioinformatics/master data res 2/venn_final_smalltext.png",
         plot = v,
         width = 5, height = 4, units = "in", dpi = 300)
  
######
  ##VEEN WWTPS
  suppressPackageStartupMessages({
    library(microeco)
    library(ggplot2)
  })
  
  # ترتيب المراحل (غيّريه لو مناسبك ترتيب تاني)
  stage_order <- c("Inlet","Primary sedimentation","Aerobic",
                   "Secondery sedimentation","Activated sludge",
                   "Excess sludge","Outlet")
  
  # تطبيع اسم WWTP (يشيل "WWTP" لو موجود ويصغّر الحروف)
  norm_wwtp <- function(x) sub("\\s*WWTP\\s*$","", trimws(as.character(x)), ignore.case = TRUE)
  
  # دالة: تبني subset للمحطة
  subset_mt_by_wwtp <- function(mt, w_label) {
    # فلترة العينات باسم مطبّع
    sam_ids <- rownames(mt$sample_table)[ tolower(norm_wwtp(mt$sample_table$WWTP)) == tolower(w_label) ]
    if (!length(sam_ids)) return(NULL)
    
    # قصّ الـ OTU للأعمدة المختارة
    cnt <- mt$otu_table[, intersect(sam_ids, colnames(mt$otu_table)), drop = FALSE]
    if (ncol(cnt) == 0) return(NULL)
    
    # شيل التاكسونات صفر تمامًا بعد الفلترة
    cnt <- cnt[rowSums(cnt) > 0, , drop = FALSE]
    if (nrow(cnt) == 0) return(NULL)
    
    # جداول فرعية
    tax_sub  <- mt$tax_table[rownames(cnt), , drop = FALSE]
    meta_sub <- mt$sample_table[colnames(cnt), , drop = FALSE]
    
    # Stage كـ factor مرتبة
    if (!is.factor(meta_sub$Stage)) meta_sub$Stage <- factor(meta_sub$Stage)
    meta_sub$Stage <- factor(as.character(meta_sub$Stage), levels = stage_order)
    
    microtable$new(
      otu_table    = as.data.frame(cnt, check.names = FALSE),
      tax_table    = as.data.frame(tax_sub, check.names = FALSE),
      sample_table = as.data.frame(meta_sub, check.names = FALSE),
      phylo_tree   = mt$phylo_tree
    )
  }
  
  # مجلد الإخراج
  out_dir <- "D:/Bioinformatics/master data res 2/Venn_by_WWTP"
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  # المحطات المطلوبة بالأسماء «من غير WWTP»
  wwtps_target <- c("Zenin", "Tanan")
  
  for (w in wwtps_target) {
    mt_w <- subset_mt_by_wwtp(mt, w)
    if (is.null(mt_w)) {
      message("لا توجد بيانات للمحطة: ", w, " — تخطّي.")
      next
    }
    
    # دمج العينات كـ مجتمع واحد لكل Stage
    tmp <- mt_w$merge_samples("Stage")
    
    # ـــ Venn عادي
    tv <- trans_venn$new(tmp, ratio = NULL)
    p1 <- tv$plot_venn()
    
    # اسم عرض لطيف ووسم للملفات
    display_w <- w
    tag_w     <- gsub("\\s+","", display_w)
    
    ggsave(file.path(out_dir, paste0("Venn_Stages__", tag_w, ".png")),
           plot = p1, width = 8, height = 6, units = "in", dpi = 300)
    
    # ـــ Venn مع seqratio + تصغير النص
    tv2 <- trans_venn$new(tmp, ratio = "seqratio")
    p2  <- tv2$plot_venn() +
      theme(
        text = element_text(size = 8),
        plot.title = element_text(size = 10),
        legend.text = element_text(size = 8),
        legend.title = element_text(size = 9)
      )
    
    ggsave(file.path(out_dir, paste0("Venn_Stages_seqratio__", tag_w, ".png")),
           plot = p2, width = 5, height = 4, units = "in", dpi = 300)
    
    message("✅ Saved Venn for ", display_w)
  }
  suppressPackageStartupMessages({
    library(microeco)
    library(ggplot2)
  })
  
  # ترتيب المراحل على المحور (عدّليه لو لزم)
  stage_order <- c("Inlet","Primary sedimentation","Aerobic",
                   "Secondery sedimentation","Activated sludge",
                   "Excess sludge","Outlet")
  
  # تطبيع اسم WWTP (يشيل "WWTP" لو موجود ويصغّر الحروف)
  norm_wwtp <- function(x) sub("\\s*WWTP\\s*$","", trimws(as.character(x)), ignore.case = TRUE)
  
  # ===== دالة: تبني subset للمحطة + الـFunction =====
  subset_mt_by_w_f <- function(mt, w_label, func_label) {
    # فلترة العينات باسم مطبّع (Zenin أو Tanan سواء فيها WWTP أو لا)
    sam_ids <- rownames(mt$sample_table)[ tolower(norm_wwtp(mt$sample_table$WWTP)) == tolower(w_label) ]
    if (!length(sam_ids)) return(NULL)
    
    # فلترة التاكسونات حسب Function (بعد trim)
    fun_vec <- trimws(as.character(mt$tax_table$Function))
    tax_ids <- rownames(mt$tax_table)[ fun_vec == func_label ]
    if (!length(tax_ids)) return(NULL)
    
    # قصّ OTU
    cnt <- mt$otu_table[ intersect(tax_ids, rownames(mt$otu_table)),
                         intersect(sam_ids, colnames(mt$otu_table)), drop = FALSE ]
    if (nrow(cnt) == 0 || ncol(cnt) == 0) return(NULL)
    
    # شيل التاكسونات صفر فقط (خلي كل الـStages حتى لو صفر)
    cnt <- cnt[rowSums(cnt) > 0, , drop = FALSE]
    if (nrow(cnt) == 0) return(NULL)
    
    tax_sub  <- mt$tax_table[rownames(cnt), , drop = FALSE]
    meta_sub <- mt$sample_table[colnames(cnt), , drop = FALSE]
    if (!is.factor(meta_sub$Stage)) meta_sub$Stage <- factor(meta_sub$Stage)
    meta_sub$Stage <- factor(as.character(meta_sub$Stage), levels = stage_order)
    
    microtable$new(
      otu_table    = as.data.frame(cnt, check.names = FALSE),
      tax_table    = as.data.frame(tax_sub, check.names = FALSE),
      sample_table = as.data.frame(meta_sub, check.names = FALSE),
      phylo_tree   = mt$phylo_tree
    )
  }
  
  # ===== دالة: ترسم Venn على مستوى الـStages بعد دمج العينات داخل كل Stage =====
  plot_stage_venn_for_w_f <- function(mt, w, f, out_dir) {
    mt_sub <- subset_mt_by_w_f(mt, w, f)
    if (is.null(mt_sub)) {
      message("⏭️ تخطّي: لا توجد بيانات لـ WWTP=", w, " × Function=", f)
      return(invisible(NULL))
    }
    
    # دمج العينات ك Community لكل Stage
    tmp <- mt_sub$merge_samples("Stage")
    
    # بعد الدمج: احتفظ فقط بالمراحل التي فيها قراءات (>0) علشان Venn يبقى منطقي
    keep_stages <- colSums(tmp$otu_table) > 0
    if (!any(keep_stages) || sum(keep_stages) < 2) {
      message("⏭️ تخطّي: أقل من مرحلتين ذوات قراءات لـ WWTP=", w, " × Function=", f)
      return(invisible(NULL))
    }
    # كوّن microtable جديد بعد تقليص المراحل
    tmp2 <- microtable$new(
      otu_table    = as.data.frame(tmp$otu_table[, keep_stages, drop = FALSE], check.names = FALSE),
      tax_table    = as.data.frame(tmp$tax_table, check.names = FALSE),
      sample_table = as.data.frame(tmp$sample_table[keep_stages, , drop = FALSE], check.names = FALSE),
      phylo_tree   = tmp$phylo_tree
    )
    
    # أسماء ألطف للعنوانين والملفات
    display_w <- sub("\\s*WWTP\\s*$","", w)               # Zenin / Tanan
    tag_w     <- gsub("\\s+","", display_w)               # Zenin / Tanan (بدون مسافات)
    tag_f     <- gsub("\\s+","", f)
    
    # 1) Venn عادي
    tv1 <- trans_venn$new(tmp2, ratio = NULL)
    p1  <- tv1$plot_venn() + ggtitle(paste(display_w, "—", f))
    ggsave(file.path(out_dir, paste0("Venn_Stages__", tag_w, "__", tag_f, ".png")),
           plot = p1, width = 8, height = 6, units = "in", dpi = 300)
    
    # 2) Venn مع seqratio + تصغير النص
    tv2 <- trans_venn$new(tmp2, ratio = "seqratio")
    p2  <- tv2$plot_venn() +
      ggtitle(paste(display_w, "—", f, "(seqratio)")) +
      theme(
        text = element_text(size = 8),
        plot.title = element_text(size = 10),
        legend.text = element_text(size = 8),
        legend.title = element_text(size = 9)
      )
    ggsave(file.path(out_dir, paste0("Venn_Stages_seqratio__", tag_w, "__", tag_f, ".png")),
           plot = p2, width = 5, height = 4, units = "in", dpi = 300)
    
    message("✅ Saved Venn: ", display_w, " × ", f)
    invisible(list(plain = p1, seqratio = p2))
  }
  
  # ===== شغّل لكل (Zenin/Tanan × Phototrophic/Parasitic/Consumer) =====
  out_dir <- "D:/Bioinformatics/master data res 2/Venn_by_WWTP_Function"
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  wwtps  <- c("Zenin", "Tanan")
  funcs  <- c("Phototrophic", "Parasitic", "Consumer")
  
  for (w in wwtps) {
    for (f in funcs) {
      plot_stage_venn_for_w_f(mt, w, f, out_dir)
    }
  }
  
#####################
#2.Diversity-based class
t1 <- trans_alpha$new(dataset = mt, group = "Stage")
  # return t1$data_stat
  head(t1$data_stat)
  write.csv(t1$data_alpha, "D:/Bioinformatics/master data res 2/alpha_diversity_by_sample.csv", row.names = FALSE)
  write.csv(t1$data_stat, "D:/Bioinformatics/master data res 2/alpha_diversity_by_stage.csv", row.names = FALSE)
  t1$cal_diff(method = "KW")
  write.csv(t1$res_diff, "D:/Bioinformatics/master data res 2/alpha_kw_results.csv", row.names = FALSE)
  t1$cal_diff(method = "KW_dunn")
  write.csv(t1$res_diff, "D:/Bioinformatics/master data res 2/alpha_kw_dunn_results.csv", row.names = FALSE)
  t1$cal_diff(method = "anova")
  # return t1$res_diff
  head(t1$res_diff)  
  write.csv(t1$res_diff, "D:/Bioinformatics/master data res 2/alpha_anova_duncan_results.csv", row.names = FALSE)
  t1 <- trans_alpha$new(dataset = mt, group = "Stage")
  t1$cal_diff(method = "anova", formula = "Stage+WWTP")
  head(t1$res_diff)
  # see the help document for the usage of formula  
  t1$cal_diff(method = "anova")
  # y_increase can adjust the distance from the letters to the highest point
  t1$plot_alpha(measure = "Chao1", y_increase = 0.3)
  t1$plot_alpha(measure = "Chao1", y_increase = 0.1)
  # add_sig_text_size: letter size adjustment
  t1$plot_alpha(measure = "Chao1", add_sig_text_size = 6, add = "jitter", order_x_mean = TRUE)  
  p <- t1$plot_alpha(measure = "Chao1",
                     add_sig_text_size = 6,
                     add = "jitter",
                     order_x_mean = TRUE)
  
  ggsave("D:/Bioinformatics/master data res 2/alpha_chao1_jitter_sig.png",
         plot = p, width = 8, height = 6, units = "in", dpi = 300)
  
  
  t1$res_diff %<>% base::subset(Significance != "ns")
  t1$plot_alpha(measure = "Chao1", add = "dotplot", xtext_size = 15)  
  p <- t1$plot_alpha(measure = "Chao1", add = "dotplot", xtext_size = 15)
  ggsave("D:/Bioinformatics/master data res 2/alpha_chao1_dotplot.png",
         plot = p, width = 8, height = 6, units = "in", dpi = 300)
  ##2.PCO
  mt$cal_betadiv(distmethod = "bray")
  
   t1 <- trans_beta$new(dataset = mt, group = "Stage", measure = "bray")
   t1$cal_ordination(method = "PCoA")
   # t1$res_ordination is the ordination result list
   class(t1$res_ordination)
   # plot the PCoA result with confidence ellipse
   t1$plot_ordination(plot_color = "Stage", plot_shape = "Stage", plot_type = c("point", "ellipse"))   
   # احفظ الرسم أولاً داخل متغير
   p <- t1$plot_ordination(
     plot_color = "Stage",
     plot_shape = "Stage",
     plot_type = c("point", "ellipse")
   )
   
   # عدلي عليه
   p <- p +
     theme_classic() +  # شكل نظيف
     theme(
       axis.title = element_text(size = 16, face = "bold"),
       axis.text = element_text(size = 12),
       legend.title = element_text(size = 14, face = "bold"),
       legend.text = element_text(size = 12),
       legend.position = "right",   # ممكن تخليها "bottom" لو حابة
       plot.title = element_text(hjust = 0.5, face = "bold", size = 18)
     ) +
     labs(
       title = "Beta-diversity (Bray-Curtis) - PCoA by Stage",
       x = paste0("PCo1 [", round(t1$var_exp[1] * 100, 1), "%]"),
       y = paste0("PCo2 [", round(t1$var_exp[2] * 100, 1), "%]")
     )
print(p)   
ggsave("D:/Bioinformatics/master data res 2/beta_pcoa_by_stage.png",
       plot = p, width = 8, height = 6, dpi = 300, units = "in")
#################################################

###########################
#gephi
#.trans_network
t1 <- trans_network$new(dataset = mt, cor_method = "spearman", filter_thres = 0.001)
t1$res_cor_p
# require WGCNA package
if(!require("WGCNA")) install.packages("WGCNA", repos = BiocManager::repositories())
t1 <- trans_network$new(dataset = mt, cor_method = "spearman", use_WGCNA_pearson_spearman = TRUE, filter_thres = 0.0001)
# construct network; require igraph package
t1$cal_network(COR_p_thres = 0.01, COR_optimization = TRUE)
# use arbitrary coefficient threshold to contruct network
t1$cal_network(COR_p_thres = 0.01, COR_cut = 0.7)
# return t1$res_network
# invoke igraph cluster_fast_greedy function for this undirected network 
t1$cal_module(method = "cluster_fast_greedy")
# require rgexf package to be installed
t1$save_network(filepath = "D:/Bioinformatics/master data res 2/Network gephi/network.gexf")
#GEPHI
library(readr)
library(dplyr)
# ملف الـ Nodes من Gephi
# اقرأ الملفات
nodes <- read_csv("D:/Bioinformatics/master data res 2/Network gephi/network.csv")
taxa  <- read_csv("D:/Bioinformatics/master data res 2/basic_files/clean_tax_table.csv")
# أول 20 قيمة من كل ملف
head(nodes$Label, 20)
head(taxa$Label, 20)
# (اختياري) بصّي على الأعمدة للتأكد
names(nodes)
names(taxa)

# نشوف القيم الفريدة في nodes
unique(nodes$Label)

# نشوف القيم الفريدة في taxa
unique(taxa$Label)

# دمج على العمود Label
nodes_joined <- nodes %>%
  left_join(taxa %>% select(Label, Function), by = "Label")

# حفظ الملف الجديد
write_csv(nodes_joined, 
          "D:/Bioinformatics/master data res 2/Network gephi/NODE_with_function.csv")
head(nodes_joined)
table(is.na(nodes_joined$Function))  # تشوفي كام Node مالهوش Function
library(dplyr)

summary_fun <- nodes_joined %>%
  summarize(
    total = n(),
    matched = sum(!is.na(Function)),
    unmatched = sum(is.na(Function)),
    match_rate = round(100*matched/total, 1)
  )
summary_fun

# لو عايزة تشوفي أول شوية Labels ما اتلقتش ليها Function:
nodes_joined %>% filter(is.na(Function)) %>% select(Label) %>% head(20)

library(dplyr)

library(readr); library(dplyr); library(tibble)
library(readr)
library(dplyr)
library(tibble)

library(dplyr)
library(readr)

# اقرأ الملفات
edges <- read_csv("D:/Bioinformatics/master data res 2/Network gephi/edges.csv")
nodes <- read_csv("D:/Bioinformatics/master data res 2/Network gephi/NODE_with_function.csv")

# خريطة واحدة فيها Id -> (Label, Function)
map <- nodes %>%
  select(Id, Label, Function)

# دمج الأطراف مع إعادة تسمية الأعمدة قبل الدمج لتجنب التضارب
edges_annot <- edges %>%
  left_join(map %>% rename(SourceLabel = Label,
                           Function_Source = Function),
            by = c("Source" = "Id")) %>%
  left_join(map %>% rename(TargetLabel = Label,
                           Function_Target = Function),
            by = c("Target" = "Id")) %>%
  mutate(
    F_min = pmin(Function_Source, Function_Target, na.rm = TRUE),
    F_max = pmax(Function_Source, Function_Target, na.rm = TRUE),
    Function_Pair = paste0(F_min, "_", F_max)
  ) %>%
  select(Source, Target, Weight,
         SourceLabel, TargetLabel,
         Function_Source, Function_Target, Function_Pair)

# حفظ النتيجة
write_csv(edges_annot,
          "D:/Bioinformatics/master data res 2/Network gephi/edges_with_functionpair.csv")

# تشيك سريع
edges_annot %>%
  summarize(
    total = n(),
    both_have_func = sum(!is.na(Function_Source) & !is.na(Function_Target)),
    match_rate = round(100 * both_have_func / n(), 1)
  )









###################################################

t1$cal_sum_links(taxa_level = "Phylum")
# interactive visualization; require chorddiag package; see https://github.com/mattflor/chorddiag
t1$plot_sum_links(plot_pos = TRUE, plot_num = 10, color_values = RColorBrewer::brewer.pal(10, "Paired"))
# From v1.2.0, method = "circlize" is available for conveniently saving the static plot
# If circlize package is not installed, first run: install.packages("circlize")
t1$plot_sum_links(method = "circlize", transparency = 0.2, annotationTrackHeight = circlize::mm_h(c(5, 5)))







##########
# calculate network attributes
t1$cal_network_attr()
t1$res_network_attr
# get node properties
t1$get_node_table(node_roles = TRUE)
# return t1$res_node_table
# get edge properties
t1$get_edge_table()
# return t1$res_edge_table 
t1$get_adjacency_matrix()
# return t1$res_adjacency_matrix
# add_label = TRUE can be used to directly add text label for points
t1$plot_taxa_roles(use_type = 1)
# plot node roles with phylum information
t1$plot_taxa_roles(use_type = 2)
# إزالة الأعمدة المكررة تمامًا من جدول العقد
t1$res_node_table <- t1$res_node_table[, !colnames(t1$res_node_table) %in% "Function"]

"Function" %in% colnames(t1$res_node_table)  # المفروض تطلع FALSE
# plot node roles with phylum information
t1$plot_taxa_roles(use_type = 2)
ncol(sample)

# create trans_env object
t2 <- trans_env$new(dataset = mt, add_data = sample[, 1:20])
# calculate correlations
t2$cal_cor(add_abund_table = t1$res_eigen)
# plot the correlation heatmap
t1$cal_sum_links(taxa_level = "Phylum")
# interactive visualization; require chorddiag package; see https://github.com/mattflor/chorddiag
t1$plot_sum_links(plot_pos = TRUE, plot_num = 10, color_values = RColorBrewer::brewer.pal(10, "Paired"))
# From v1.2.0, method = "circlize" is available for conveniently saving the static plot
# If circlize package is not installed, first run: install.packages("circlize")
t1$plot_sum_links(method = "circlize", transparency = 0.2, annotationTrackHeight = circlize::mm_h(c(5, 5)))
# إزالة أي صف فيه phylum مجهول
filtered_data <- mt$tax_table[mt$tax_table[, "Phylum"] != "?", ]
# ممكن كمان تشيليهم من الـ abundance table لو بتستخدميها
valid_taxa <- rownames(filtered_data)
abundance_filtered <- mt$otu_table[valid_taxa, ]
# حساب الوفرة الإجمالية لكل Phylum
phylum_abundance <- tapply(rowSums(abundance_filtered), filtered_data[, "Phylum"], sum)

# ترتيبهم من الأعلى للأقل
top_phyla <- names(sort(phylum_abundance, decreasing = TRUE))[1:7]
# نضيف phylum لكل node
tax_info <- as.data.frame(mt$tax_table)
edge_table <- t1$res_edge_table

edge_table$from_phylum <- tax_info[edge_table$from, "Phylum"]
edge_table$to_phylum <- tax_info[edge_table$to, "Phylum"]

# نفلتر المجهولين
edge_table <- edge_table[edge_table$from_phylum != "?" & edge_table$to_phylum != "?", ]

# نحتفظ فقط بالتوب Phyla
edge_table <- edge_table[edge_table$from_phylum %in% top_phyla & edge_table$to_phylum %in% top_phyla, ]

# نحسب عدد العلاقات بين كل زوج
library(dplyr)
phylum_links <- edge_table %>%
  group_by(from_phylum, to_phylum) %>%
  summarise(count = n(), .groups = "drop")

# نحولها لمصفوفة للـ circlize
library(tidyr)
link_matrix <- phylum_links %>%
  pivot_wider(names_from = to_phylum, values_from = count, values_fill = 0) %>%
  column_to_rownames("from_phylum")

# رسم الدائرة
library(circlize)
chordDiagram(as.matrix(link_matrix))
#################################################33
#####veen
## ===========================================================
##   حفظ رسومات Venn بصيغة SVG فقط بدون تحذيرات Theme
## ===========================================================
suppressPackageStartupMessages({
  library(microeco)
  library(ggplot2)
  library(svglite)
  library(ape)
  library(phyloseq)
  library(ggplotify)  # لتحويل الرسم من microeco إلى ggplot
})

## ===== الثيم العام الآمن =====
base_theme <- theme_minimal(base_size = 10) +
  theme(
    legend.title = element_text(size = 9),
    legend.text  = element_text(size = 8),
    plot.title   = element_text(size = 11, face = "bold")
  )

## ===== مجلد الإخراج =====
OUT <- "D:/Bioinformatics/master data res 2/EXPORTS_SVG_VENN"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

save_svg <- function(plot_obj, file_stub, w = 8, h = 6, units = "in"){
  ggsave(file.path(OUT, paste0(file_stub, ".svg")),
         plot   = plot_obj,
         width  = w, height = h, units = units,
         device = svglite::svglite)
}

## ---------------------------------------------------------
## 1️⃣ Venn على مستوى Stage
## ---------------------------------------------------------
tmp_stage <- mt$merge_samples("Stage")

tv_plain <- trans_venn$new(tmp_stage, ratio = NULL)
pv_plain <- as.ggplot(tv_plain$plot_venn()) + base_theme + 
  ggtitle("Venn Diagram - Stages (Presence/Absence)")
save_svg(pv_plain, "Venn_Stages_plain", w = 8, h = 6)

tv_seq <- trans_venn$new(tmp_stage, ratio = "seqratio")
pv_seq <- as.ggplot(tv_seq$plot_venn()) + base_theme +
  ggtitle("Venn Diagram - Stages (Seqratio)")
save_svg(pv_seq, "Venn_Stages_seqratio", w = 5, h = 4)

### ===========================================================
## Venn لكل WWTP × Function (Zenin/Tanan) — SVG بألوان موحّدة
## ===========================================================

## 0) تثبيت/تحميل الحزم اللازمة
if (!requireNamespace("ggVennDiagram", quietly = TRUE)) {
  install.packages("ggVennDiagram", repos = "https://cloud.r-project.org")
}
if (!requireNamespace("svglite", quietly = TRUE)) {
  install.packages("svglite", repos = "https://cloud.r-project.org")
}

suppressPackageStartupMessages({
  library(ggVennDiagram)  # رسم Venn مرن
  library(ggplot2)
  library(svglite)
  library(microeco)       # لاستخدام merge_samples وكلاس microtable
})
# ---------------------------------------------------------
## 2️⃣ Venn لكل محطة WWTP × Function
## ---------------------------------------------------------
stage_order <- c("Inlet","Primary sedimentation","Aerobic",
                 "Secondery sedimentation","Activated sludge",
                 "Excess sludge","Outlet")

norm_wwtp <- function(x)
  sub("\\s*WWTP\\s*$","", trimws(as.character(x)), ignore.case = TRUE)

subset_mt_by_w_f <- function(mt, w_label, func_label){
  sam_ids <- rownames(mt$sample_table)[
    tolower(norm_wwtp(mt$sample_table$WWTP)) == tolower(w_label)
  ]
  if(!length(sam_ids)) return(NULL)
  
  fun_vec <- trimws(as.character(mt$tax_table$Function))
  tax_ids <- rownames(mt$tax_table)[ fun_vec == func_label ]
  if(!length(tax_ids)) return(NULL)
  
  cnt <- mt$otu_table[
    intersect(tax_ids, rownames(mt$otu_table)),
    intersect(sam_ids, colnames(mt$otu_table)), drop = FALSE
  ]
  if(nrow(cnt) == 0 || ncol(cnt) == 0) return(NULL)
  cnt <- cnt[rowSums(cnt) > 0, , drop = FALSE]
  if(nrow(cnt) == 0) return(NULL)
  
  tax_sub  <- mt$tax_table[rownames(cnt), , drop = FALSE]
  meta_sub <- mt$sample_table[colnames(cnt), , drop = FALSE]
  if(!is.factor(meta_sub$Stage)) meta_sub$Stage <- factor(meta_sub$Stage)
  meta_sub$Stage <- factor(as.character(meta_sub$Stage), levels = stage_order)
  
  microtable$new(
    otu_table    = as.data.frame(cnt, check.names = FALSE),
    tax_table    = as.data.frame(tax_sub, check.names = FALSE),
    sample_table = as.data.frame(meta_sub, check.names = FALSE),
    phylo_tree   = mt$phylo_tree
  )
}

plot_stage_venn_for_w_f <- function(mt, w, f){
  mt_sub <- subset_mt_by_w_f(mt, w, f)
  if(is.null(mt_sub)) return(invisible(NULL))
  
  tmp <- mt_sub$merge_samples("Stage")
  keep_stages <- colSums(tmp$otu_table) > 0
  if(!any(keep_stages) || sum(keep_stages) < 2) return(invisible(NULL))
  
  tmp2 <- microtable$new(
    otu_table    = as.data.frame(tmp$otu_table[, keep_stages, drop = FALSE], check.names = FALSE),
    tax_table    = as.data.frame(tmp$tax_table, check.names = FALSE),
    sample_table = as.data.frame(tmp$sample_table[keep_stages, , drop = FALSE], check.names = FALSE),
    phylo_tree   = tmp$phylo_tree
  )
  
  display_w <- sub("\\s*WWTP\\s*$","", w)
  tag_w     <- gsub("\\s+","", display_w)
  tag_f     <- gsub("\\s+","", f)
  
  # 1) Presence/absence
  tv1 <- trans_venn$new(tmp2, ratio = NULL)
  p1  <- as.ggplot(tv1$plot_venn()) + base_theme +
    ggtitle(paste(display_w, "—", f))
  save_svg(p1, paste0("Venn_Stages__", tag_w, "__", tag_f), w = 8, h = 6)
  
  # 2) seqratio
  tv2 <- trans_venn$new(tmp2, ratio = "seqratio")
  p2  <- as.ggplot(tv2$plot_venn()) + base_theme +
    ggtitle(paste(display_w, "—", f, "(Seqratio)"))
  save_svg(p2, paste0("Venn_Stages_seqratio__", tag_w, "__", tag_f), w = 5, h = 4)
  
  invisible(TRUE)
}

wwtps <- c("Zenin", "Tanan")
funcs <- c("Phototrophic", "Parasitic", "Consumer")

for(w in wwtps){
  for(f in funcs){
    plot_stage_venn_for_w_f(mt, w, f)
  }
}

message("✅ تم حفظ جميع ملفات Venn بصيغة SVG في: ", OUT)
## ==========================   
## Venn (Inlet vs Outlet) لِـ Zenin & Tanan — SVG بألوان ثابتة
## ==========================
# تثبيت/تحميل الحزم
if (!requireNamespace("VennDiagram", quietly = TRUE)) {
  install.packages("VennDiagram", repos = "https://cloud.r-project.org")
}
if (!requireNamespace("svglite", quietly = TRUE)) {
  install.packages("svglite", repos = "https://cloud.r-project.org")
}
suppressPackageStartupMessages({
  library(VennDiagram)  # رسم Venn ثنائي بألوان ثابتة
  library(grid)         # grid.draw
  library(svglite)      # SVG output
})

# مجلد الإخراج
OUT <- "D:/Bioinformatics/master data res 2/EXPORTS_SVG_VENN"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# ألوان ثابتة للدائرتين (غيّريها لو حابة):
COL_INLET  <- "#BFDCD4"  # تركواز باهت (زي الصورة)
COL_OUTLET <- "#F3C6A6"  # خوخي باهت  (زي الصورة)
# لو عايزة برتقالي/أخضر بدلاً منهم:
# COL_INLET  <- "#ff7f0e"
# COL_OUTLET <- "#2ca02c"

# ترتيب المراحل
stage_order <- c("Inlet","Primary sedimentation","Aerobic",
                 "Secondery sedimentation","Activated sludge",
                 "Excess sludge","Outlet")

# تطبيع اسم WWTP
norm_wwtp <- function(x) sub("\\s*WWTP\\s*$","", trimws(as.character(x)), ignore.case = TRUE)

# استخراج مجموعات Presence/Absence لـ Inlet و Outlet من محطة واحدة
get_inlet_outlet_sets <- function(mt, w_label){
  # فلترة العينات للمحطة
  sam_ids <- rownames(mt$sample_table)[ tolower(norm_wwtp(mt$sample_table$WWTP)) == tolower(w_label) ]
  if (!length(sam_ids)) return(NULL)
  cnt <- mt$otu_table[, intersect(sam_ids, colnames(mt$otu_table)), drop = FALSE]
  if (ncol(cnt) == 0) return(NULL)
  
  meta <- mt$sample_table[colnames(cnt), , drop = FALSE]
  # تأكيد Stage
  if (!is.factor(meta$Stage)) meta$Stage <- factor(meta$Stage)
  meta$Stage <- factor(as.character(meta$Stage), levels = stage_order)
  
  # أعمدة Inlet / Outlet
  cols_in  <- rownames(meta)[meta$Stage == "Inlet"]
  cols_out <- rownames(meta)[meta$Stage == "Outlet"]
  
  cols_in  <- intersect(cols_in,  colnames(cnt))
  cols_out <- intersect(cols_out, colnames(cnt))
  if (length(cols_in) == 0 || length(cols_out) == 0) return(NULL)
  
  # presence/absence
  set_in  <- rownames(cnt)[ rowSums(cnt[, cols_in,  drop = FALSE] > 0) > 0 ]
  set_out <- rownames(cnt)[ rowSums(cnt[, cols_out, drop = FALSE] > 0) > 0 ]
  
  list(inlet = unique(set_in), outlet = unique(set_out))
}

# رسم وحفظ Venn ثنائي بـ SVG
save_pairwise_venn_svg <- function(A, B, name_svg,
                                   colA = COL_INLET, colB = COL_OUTLET,
                                   alphaA = 0.7, alphaB = 0.7,
                                   cex_counts = 2.5, cex_cat = 2.8){
  area1 <- length(A)
  area2 <- length(B)
  cross <- length(intersect(A, B))
  
  # جهاز SVG
  file_svg <- file.path(OUT, paste0(name_svg, ".svg"))
  svglite::svglite(file_svg, width = 10, height = 7)  # حجم مناسب للنشر/Illustrator
  
  grid.newpage()
  vp <- viewport(x = 0.5, y = 0.5, width = 0.9, height = 0.9)
  pushViewport(vp)
  
  g <- draw.pairwise.venn(
    area1 = area1, area2 = area2, cross.area = cross,
    category = c("Inlet", "Outlet"),
    fill = c(colA, colB),
    alpha = c(alphaA, alphaB),
    lwd = 0,                      # بدون حواف سوداء
    cat.col = c("black","black"), # لون أسماء المجموعات
    cat.cex = cex_cat,            # حجم نص Inlet/Outlet
    cex = cex_counts,             # حجم الأرقام
    ind = FALSE
  )
  grid.draw(g)
  popViewport()
  dev.off()
  message("💾 تم حفظ: ", file_svg)
}

# تشغيل لِـ Zenin و Tanan
for (w in c("Zenin","Tanan")) {
  sets <- get_inlet_outlet_sets(mt, w)
  if (is.null(sets)) { message("⏭️ لا توجد بيانات كافية لـ ", w); next }
  save_pairwise_venn_svg(sets$inlet, sets$outlet, paste0("Venn_Inlet_vs_Outlet__", w))
}

message("✅ SVGs النهائية (بدون تسطير) في: ", OUT)

