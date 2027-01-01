# 三种家禽卵黄小囊泡的 sRNA-seq 分析

为验证实验室所开发的禽蛋卵黄小囊泡提取方法的可靠性，并初步探究常见家禽（本项目中为鸡、鸭、鹌鹑）卵黄小囊泡中的 miRNA 组成是否相似，对鸡蛋、鸭蛋、鹌鹑蛋的卵黄小囊泡样本进行 sRNA-seq，并比对到多物种 miRNA 库  

Raw data：双端测序，读长为 150bp。序列样式为：

```bash
@A00202:2012:HKFFGDSXF:3:1101:9372:1000 1:N:0:CCAACA+NGGGGGGG
TNGCGTGGGTTCGAATAGATCGGAAGAGCACACGTCTGAACTCCAGTCACCCAACAATCTCGTATTCCGTCTTGGGCTTGAAAACCGTGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG
```

## 1. fastQC

```bash
mkdir -p 01_fastqc_reports
find rawdata -type f -name "*.fastq.gz" -exec fastqc --outdir 01_fastqc_reports/ -t 3 {} +
multiqc 01_fastqc_reports/ -o 01_fastqc_reports/multiqc_output/
```

## 2. 去接头

```bash
mkdir -p 02_trimmed_reads
trim_galore --paired \
    -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC \
    -a2 GATCGTCGGACTGTAGAACTCTGAACGTGTAGATCTCGGTGGTCGCCGTATCATT \
    --length 15 --max_length 45 -q 0 --stringency 34 -o 02_trimmed_reads/chicken --fastqc \
    rawdata/chicken/1_S9_L003_R1_001.fastq.gz rawdata/chicken/1_S9_L003_R2_001.fastq.gz
trim_galore --paired \
    -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC \
    -a2 GATCGTCGGACTGTAGAACTCTGAACGTGTAGATCTCGGTGGTCGCCGTATCATT \
    --length 15 --max_length 45 -q 0 --stringency 34 -o 02_trimmed_reads/duck --fastqc \
    rawdata/duck/2_S3_L004_R1_001.fastq.gz rawdata/duck/2_S3_L004_R2_001.fastq.gz
trim_galore --paired \
    -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC \
    -a2 GATCGTCGGACTGTAGAACTCTGAACGTGTAGATCTCGGTGGTCGCCGTATCATT \
    --length 15 --max_length 45 -q 0 --stringency 34 -o 02_trimmed_reads/quail --fastqc \
    rawdata/quail/4_S4_L004_R1_001.fastq.gz rawdata/quail/4_S4_L004_R2_001.fastq.gz
multiqc 02_trimmed_reads -o 02_trimmed_reads/multiqc_report/
```

## 3. 比对

- 采用 SPORTS1.1 进行比对。鸡样本比对至 SPORTS Gallus_gallus 的参考库（rRNA 库使用人的，因为鸡的不够全）；鸭与鹌鹑样本仅比对基因组与 miRNA 库
- 基因组：统一使用鸡的基因组（SPORTS 强制要求比对到基因组。对于鸭与鹌鹑样本，由于关注的是 miRNA，所以基因组的选择没有影响）
- miRNA：比对到 miRBase 的成熟体 miRNA 库。miRBase 对鸟类 miRNA 的覆盖可能不全，故建立一个涵盖 miRBase 所有鸟类、人类、小鼠、斑马鱼的 miRNA 库``unified_mirna``（通过``miRBase/get_species_mirna.py``提取相应物种 miRNA，再用``miRBase/get_unified_mirna.R``将序列相同的 miRNA 统一注释）

```bash
mkdir -p 03_sports_match

mkdir -p 03_sports_match/chicken
gunzip -k 02_trimmed_reads/chicken/1_S9_L003_R1_001_val_1.fq.gz 
sports.pl \
   -i 02_trimmed_reads/chicken/1_S9_L003_R1_001_val_1.fq \
   -p 12 \
   -M 1 \
   -g ~/SPORTS1.1/reference/Gallus_gallus/UCSC/galGal5/Sequence/BowtieIndex/genome \
   -m ~/LD/poultry_sRNA-seq_analysis/miRBase/unified_mirna/unified_mirna \
   -r ~/SPORTS1.1/reference/Homo_sapiens/rRNAdb/human_rRNA \
   -t ~/SPORTS1.1/reference/Gallus_gallus/GtRNAdb/galGal4-tRNAs \
   -w ~/SPORTS1.1/reference/Gallus_gallus/piRBase/piR_gga_v1.0 \
   -e ~/SPORTS1.1/reference/Gallus_gallus/Ensembl/Gallus_gallus.Gallus_gallus-5.0.ncrna \
   -f ~/SPORTS1.1/reference/Gallus_gallus/Rfam_12.3/Rfam-12.3-chicken \
   -o 03_sports_match/chicken/mature_miRNA_output_M1/
rm 02_trimmed_reads/chicken/1_S9_L003_R1_001_val_1.fq

mkdir -p 03_sports_match/duck
gunzip -k 02_trimmed_reads/duck/2_S3_L004_R1_001_val_1.fq.gz 
sports.pl \
   -i 02_trimmed_reads/duck/2_S3_L004_R1_001_val_1.fq \
   -p 12 \
   -M 1 \
   -g ~/SPORTS1.1/reference/Gallus_gallus/UCSC/galGal5/Sequence/BowtieIndex/genome \
   -m ~/LD/poultry_sRNA-seq_analysis/miRBase/unified_mirna/unified_mirna \
   -o 03_sports_match/duck/mature_miRNA_output_M1/
rm 02_trimmed_reads/duck/2_S3_L004_R1_001_val_1.fq

mkdir -p 03_sports_match/quail
gunzip -k 02_trimmed_reads/quail/4_S4_L004_R1_001_val_1.fq.gz 
sports.pl \
   -i 02_trimmed_reads/quail/4_S4_L004_R1_001_val_1.fq \
   -p 12 \
   -M 1 \
   -g ~/SPORTS1.1/reference/Gallus_gallus/UCSC/galGal5/Sequence/BowtieIndex/genome \
   -m ~/LD/poultry_sRNA-seq_analysis/miRBase/unified_mirna/unified_mirna \
   -o 03_sports_match/quail/mature_miRNA_output_M1/
rm 02_trimmed_reads/quail/4_S4_L004_R1_001_val_1.fq
```

## 4. 形成 miRNA 表达矩阵

读取 SPORTS 输出的``output.txt``文件，对于有多个 miRNA 注释的序列，保留物种优先级最高的注释
```R
dir.create('04_miRNA_count_matrix')
library(dplyr)
library(tidyverse)
priority <- c("gga", 'apl', "cli", "tgu", "hsa", "mmu", 'dre')   # 物种优先级
# 主处理函数
process_annotations <- function(data, priority_list) {
  result <- data %>% 
    filter(grepl("gga|apl|cli|tgu|hsa|mmu|dre", Annotation)) %>%   # 过滤出miRNA
    mutate(annotations = str_split(Annotation, ";")) %>%   # 分割Annotation中的多个注释
    unnest(annotations) %>%   # 展开为长格式，每个注释一行
    mutate(annotations = str_trim(annotations)) %>%
    mutate(species = str_extract(annotations, "^[^-]+")) %>%     # 提取物种前缀（第一个'-'之前的部分）
    # 分配优先级分数
    mutate(
      priority_score = match(species, priority_list),
      priority_score = ifelse(is.na(priority_score), length(priority_list) + 1, priority_score)
    ) %>%
    group_by(ID) %>%   # 按ID分组，选择优先级最高的注释
    arrange(priority_score, .by_group = TRUE) %>%
    filter(priority_score == min(priority_score)) %>%   # 只保留优先级最高的注释
    # 计算平分后的Reads
    mutate(
      annotation_count = n(),  # 该ID下优先级最高的注释数量
      divided_reads = ifelse(annotation_count > 0, Reads / annotation_count, Reads)
    ) %>%
    ungroup() %>%
    select(ID, Sequence, Length, divided_reads, Match_Genome, annotations, species, annotation_count) %>%   # 选择需要的列
    rename(Reads = divided_reads, Annotation = annotations) %>%
    arrange(match(ID, data$ID)) %>%   # 如果需要，可以按原始顺序恢复
    group_by(Annotation) %>% summarise(total_reads = sum(Reads))
  
  return(result)
}
# 使用函数处理数据
output_chicken <- read.table('03_sports_match/chicken/mature_miRNA_output_M1/1_1_S9_L003_R1_001_val_1/1_S9_L003_R1_001_val_1_result/1_S9_L003_R1_001_val_1_output.txt', header = T)
count_chicken <- process_annotations(output_chicken, priority) %>% mutate(sample = 'Chicken')
output_duck <- read.table('03_sports_match/duck/mature_miRNA_output_M1/1_2_S3_L004_R1_001_val_1/2_S3_L004_R1_001_val_1_result/2_S3_L004_R1_001_val_1_output.txt', header = T)
count_duck <- process_annotations(output_duck, priority) %>% mutate(sample = 'Duck') 
output_quail <- read.table('03_sports_match/quail/mature_miRNA_output_M1/1_4_S4_L004_R1_001_val_1/4_S4_L004_R1_001_val_1_result/4_S4_L004_R1_001_val_1_output.txt', header = T)
count_quail <- process_annotations(output_quail, priority) %>% mutate(sample = 'Quail')
long_data <- bind_rows(count_chicken, count_duck, count_quail)
colnames(long_data) <- c('miRNA', 'Reads', 'Sample')
count_matrix <- long_data %>% pivot_wider(names_from = Sample, values_from = Reads, values_fill = 0) %>% as.data.frame()
write.csv(count_matrix, '04_miRNA_count_matrix/count_matrix_M1.csv', row.names=F)
```

## 5. 绘图
```R
library(dplyr)
library(ggplot2)
```
sRNA 组成的饼图：
```R
chicken_summary <- read.table('03_sports_match/chicken/mature_miRNA_output_M1/1_1_S9_L003_R1_001_val_1/1_S9_L003_R1_001_val_1_result/1_S9_L003_R1_001_val_1_summary.txt', header = T)

miRNA <- chicken_summary %>% filter(Class %in% c('miRBase-miRNA_Match_Genome','miRBase-miRNA_Unmatch_Genome','ensembl-miRNA_Match_Genome','ensembl-miRNA_UnMatch_Genome')) %>% filter(Sub_Class == '-')
miRNA_num <- sum(miRNA$Reads)
rRNA <- chicken_summary %>% filter(Class %in% c('rRNAdb-rRNA_Match_Genome', 'ensembl-Mt_rRNA_Match_Genome','ensembl-Mt_rRNA_Unmatch_Genome', 'ensembl-rRNA_Match_Genome','Rfam-rRNA_Match_Genome','ensembl-rRNA_Unmatch_Genome','Rfam-rRNA_Unmatch_Genome')) %>% filter(Sub_Class == '-')
rRNA_num <- sum(rRNA$Reads)
tRNA <- chicken_summary %>% filter(Class %in% c('GtRNAdb-mature-tRNA_Match_Genome','GtRNAdb-mature-tRNA_5_end_Match_Genome','GtRNAdb-mature-tRNA_3_end_Match_Genome','GtRNAdb-mature-tRNA_CCA_end_Match_Genome','GtRNAdb-mature-tRNA_Unmatch_Genome','GtRNAdb-mature-tRNA_5_end_Unmatch_Genome','GtRNAdb-mature-tRNA_CCA_end_Unmatch_Genome','GtRNAdb-mature-tRNA_3_end_Unmatch_Genome')) %>% filter(Sub_Class == '-')
tRNA_num <- sum(tRNA$Reads)
piRNA <- chicken_summary %>% filter(Class %in% c('piRNAdb-piRNA_Match_Genome', 'piRNAdb-piRNA_Unmatch_Genome'))
piRNA_num <- sum(piRNA$Reads)
lincRNA <- chicken_summary %>% filter(Class %in% c('ensembl-lincRNA_Match_Genome','ensembl-lincRNA_Unmatch_Genome'))
lincRNA_num <- sum(lincRNA$Reads)
other <- chicken_summary %>% filter(Sub_Class == '-') %>% filter(!(Class %in% c('Clean_Reads','Match_Genome','miRBase-miRNA_Match_Genome','miRBase-miRNA_Unmatch_Genome','ensembl-miRNA_Match_Genome','ensembl-miRNA_UnMatch_Genome',
  'rRNAdb-rRNA_Match_Genome', 'ensembl-Mt_rRNA_Match_Genome','ensembl-Mt_rRNA_Unmatch_Genome', 'ensembl-rRNA_Match_Genome','Rfam-rRNA_Match_Genome','ensembl-rRNA_Unmatch_Genome','Rfam-rRNA_Unmatch_Genome', 'rRNAdb-rRNA_Unmatch_Genome',
  'GtRNAdb-mature-tRNA_Match_Genome','GtRNAdb-mature-tRNA_5_end_Match_Genome','GtRNAdb-mature-tRNA_3_end_Match_Genome','GtRNAdb-mature-tRNA_CCA_end_Match_Genome','GtRNAdb-mature-tRNA_Unmatch_Genome','GtRNAdb-mature-tRNA_5_end_Unmatch_Genome','GtRNAdb-mature-tRNA_CCA_end_Unmatch_Genome','GtRNAdb-mature-tRNA_3_end_Unmatch_Genome',
  'piRNAdb-piRNA_Match_Genome', 'piRNAdb-piRNA_Unmatch_Genome',
  'ensembl-lincRNA_Match_Genome','ensembl-lincRNA_Unmatch_Genome',
  'Unannotated_Unmatch_Genome'
)))
other_num <- sum(other$Reads)
total_num <- sum(miRNA_num, rRNA_num, tRNA_num, piRNA_num, lincRNA_num, other_num)
data1 <- data.frame(Category = c('miRNA', 'rsRNA', 'tsRNA', 'piRNA', 'lincRNA', 'other'),
  number = c(miRNA_num, rRNA_num, tRNA_num, piRNA_num, lincRNA_num, other_num))
data1$Category <- factor(data1$Category, levels = c('miRNA', 'rsRNA', 'tsRNA', 'piRNA', 'lincRNA', 'other'))
data1 <- data1 %>% mutate(label = paste0(Category, ' (', sprintf("%.2f", number/total_num*100), '%)'))
colors <- c('#FD9796',"#FAAC74","#5DD00D","#509BF5","#F08CD6","#A06098")
pdf('05_figs/chicken_pie.pdf', height = 4, width = 6)
pie(data1$num, label = data1$label, col = colors, border = 'white', main = 'sRNA composition of chicken sample')
dev.off()
```
![pie](images/chicken_pie.png)

长度分布图：

```R
col <- list('miRNA'='#FD9796', 'rsRNA'="#FAAC74", 'tsRNA'="#5DD00D", 'piRNA'="#509BF5", 'lincRNA'="#F08CD6", 'other'= "#A06098")
chicken_output <- read.table('03_sports_match/chicken/mature_miRNA_output_M1/1_1_S9_L003_R1_001_val_1/1_S9_L003_R1_001_val_1_result/1_S9_L003_R1_001_val_1_output.txt', header = T)
chicken_output <- chicken_output %>% filter(Match_Genome == 'Yes' | Annotation != 'NO_Annotation') %>% 
  filter(!(Match_Genome=='NO' & grepl('-rRNA|RNY', Annotation)))   # 要求所有比对到rRNA的序列都能比对到基因组

chicken_output <- chicken_output %>% mutate(Category = case_when(
    grepl('let|miR', Annotation) ~ 'miRNA',
    grepl('rRNA', Annotation) ~ 'rsRNA',
    grepl('tRNA', Annotation) ~ 'tsRNA',
    grepl('piRNA', Annotation) ~ 'piRNA',
    grepl('lincRNA', Annotation) ~ 'lincRNA',
    TRUE ~ 'other'
))
chicken_output$Category <- factor(chicken_output$Category, levels = c('miRNA', 'rsRNA', 'tsRNA', 'piRNA', 'lincRNA', 'other'))
category_df <- chicken_output %>% group_by(Length, Category) %>% summarise(all_reads = sum(Reads), .groups = 'drop')

ggplot(category_df, aes(x = Length, y = all_reads, fill = Category)) +
  geom_col() + scale_fill_manual(values = col) + labs(y = 'Reads', title = 'Length distribution of chicken sample') + scale_y_continuous(expand=expansion(mult=c(0,0.05))) + theme_classic()
ggsave('05_figs/chicken_length_distribution.pdf', height = 4, width = 6)
```
![length](images/chicken_length_distribution.png)

样本 PCA：
```R
library(edgeR)
group <- c('Chicken', 'Duck', 'Quail')
count_matrix <- read.csv('04_miRNA_count_matrix/count_matrix_M1.csv', row.names=1)
dgelist <- DGEList(counts = count_matrix, group = group)
dgelist_norm <- calcNormFactors(dgelist, method = 'TMM')
cpm_normalized <- cpm(dgelist_norm)  
rownames(cpm_normalized) <- rownames(count_matrix)
# PCA
logcpm_data <- cpm(dgelist, log = T)
pca_data <- prcomp(t(logcpm_data), scale = T)
df <- data.frame(PC1 = pca_data$x[,1], PC2 = pca_data$x[,2], Condition = group)
ggplot(df, aes(x = PC1, y = PC2, color = Condition)) + geom_point(size=3) + labs(title = 'PCA') + theme_minimal()
ggsave('05_figs/PCA.pdf', height=4, width=6)
```
![PCA](images/PCA.png)

样本相关性：
```R
library(pheatmap)
cor_data <- cor(logcpm_data, method = 'pearson')
cor_data1 <- round(cor_data, digits = 2)
pdf('05_figs/sample_correlation.pdf', height=4, width=6)
pheatmap(cor_data1, display_numbers = T, fontsize = 10, angle_col = 45, main = 'Pearson correlation')
dev.off()
```
![correlation](images/sample_correlation.png)