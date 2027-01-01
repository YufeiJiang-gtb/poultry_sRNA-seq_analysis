# 将序列相同的统一注释
library(Biostrings)  # 用于处理fasta文件
library(dplyr)
library(stringr)

# 物种优先级顺序
species_priority <- c("gga", 'apl', "cli", "tgu", "hsa", "mmu")
input_fasta <- 'species_mirna/species_mirna.fa'
output_fasta <- 'unified_mirna/unified_mirna.fa'

# 读取fasta文件
cat("正在读取fasta文件...\n")
fasta_seq <- readDNAStringSet(input_fasta)  
# 提取序列和注释信息
sequences <- as.character(fasta_seq)
headers <- names(fasta_seq)  
# 创建数据框
seq_data <- data.frame(
    header = headers,
    sequence = sequences,
    species = str_extract(headers, "^[^-]+"),  # 提取物种前缀
    miRNA_id = str_extract(headers, "(?<=\\-).+") # 提取miRNA ID
)
cat(sprintf("原始序列数: %d\n", nrow(seq_data)))
cat("物种分布:\n")
print(table(seq_data$species))
  
# 按序列分组，选择优先级最高的物种
unified_data <- seq_data %>%
    group_by(sequence) %>%
    mutate(
      # 为每个物种分配优先级分数
      priority_score = match(species, species_priority),
      # 如果物种不在优先级列表中，给最低优先级
      priority_score = ifelse(is.na(priority_score), length(species_priority) + 1, priority_score)
    ) %>%
    # 选择优先级最高的记录（数值越小优先级越高）
    slice_min(priority_score, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    # 重新构建header：物种-miRNA_id
    mutate(new_header = paste(species, miRNA_id, sep = "-")) %>%
    select(new_header, sequence)
cat(sprintf("去重后序列数: %d\n", nrow(unified_data)))
cat("统一后的物种分布:\n")
unified_species <- str_extract(unified_data$new_header, "^[^-]+")
print(table(unified_species))

# 保存结果
cat("正在写入结果文件...\n")
# 创建DNAStringSet对象
output_seq <- DNAStringSet(unified_data$sequence)
names(output_seq) <- unified_data$new_header
# 写入fasta文件
writeXStringSet(output_seq, output_fasta)