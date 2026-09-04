# 基因调控网络性能评估系统使用说明

## 项目状态
✅ **四种方法固定种子运行已完成**  
✅ **项目文件结构已优化**  
✅ **基准对比结果已生成**  

## 文件概述

### 主要脚本
- **calculate_grn_auroc917_10Fold.m** - 核心评估脚本，支持四种GRN方法的性能评估
- **create_comparison_results.m** - 基准对比表格生成脚本（手动更新四种方法运行结果后使用）

### 数据文件结构
```
datasets/                    # 数据集文件夹
├── prewavelet-k1-hESC.mat  # 预处理基因表达数据
├── 500_ChIP-seq_hESC-network.csv  # 参考网络
├── test_data-k1-hESC-seed-*.mat    # 测试数据文件 (10个)
└── train_labels-k1-hESC-seed-*.mat # 训练标签文件 (10个)

methods/                     # 方法结果文件夹
├── GCN/                    # 图卷积网络结果
├── DEEPSEM/                # 深度语义方法结果
├── PPCOR/                  # 偏相关方法结果
└── PIDC/                   # 部分信息分解方法结果

results/                     # 输出结果文件夹
├── temp_data/              # 临时数据存储
├── training_datasets/      # 训练集CSV文件
└── testing_datasets/       # 测试集CSV文件

hESC_k1_fixed_runs.*        # 固定种子运行结果
hESC_k1_gcn_load_saved_runs.* # GCN加载保存数据结果
GRN_Methods_Comparison.xlsx # 四种方法对比结果表格
```

## 评估系统设计

### 数据生成机制
- **固定种子模式**: 基于文件名中的固定种子生成训练集和测试集
- **随机种子模式**: 用于生成不同的训练集/测试集样本（仅用于数据准备阶段）

### 评估执行
- **统一评估**: 所有方法都基于固定种子训练集下的输入数据进行评估
- **一致性保证**: methods/文件夹下的所有方法结果都使用相同的数据基础

### 配置说明
- `USE_FIXED_SEEDS = true`: 使用固定种子（推荐，用于正式评估）
- `USE_FIXED_SEEDS = false`: 生成随机训练/测试集（用于数据准备）

## 支持的方法类型

1. **GCN**: 图卷积网络方法 ✅ 
2. **DEEPSEM**: 深度语义方法 ✅
3. **PPCOR**: 偏相关方法 ✅
4. **PIDC**: 部分信息分解方法 ✅

*所有方法已完成固定种子模式运行并生成对比结果*

## 使用步骤

### 步骤1: 运行四种方法评估（已完成）
```matlab
% 1. GCN方法
METHOD_TYPE = 'GCN';
EVALUATION_MODE = 'FIXED_SEED';
calculate_grn_auroc917_10Fold();

% 2. DEEPSEM方法  
METHOD_TYPE = 'DEEPSEM';
calculate_grn_auroc917_10Fold();

% 3. PPCOR方法
METHOD_TYPE = 'PPCOR'; 
calculate_grn_auroc917_10Fold();

% 4. PIDC方法
METHOD_TYPE = 'PIDC';
calculate_grn_auroc917_10Fold();
```

### 步骤2: 生成对比结果表格（四种方法运行完成后）
```matlab
% 运行对比脚本生成Excel表格（基于已完成的运行结果）
create_comparison_results();
```

### 步骤3: 重新生成训练/测试集（可选）
编辑 `calculate_grn_auroc917_10Fold.m` 中的配置部分：
```matlab
USE_FIXED_SEEDS = false;  % 生成新的随机训练/测试集样本
METHOD_TYPE = 'GCN';            % 选择方法类型
```

### 步骤4: 运行评估
```matlab
calculate_grn_auroc917_10Fold();
```

## 主要输出文件

### 评估结果文件
- `hESC_k1_fixed_runs.mat/.csv` - 固定种子模式完整结果
- `hESC_k1_gcn_load_saved_runs.mat/.csv` - GCN方法加载保存数据结果
- `{method}_{mode}_runs.mat/.csv` - 各方法各模式的详细结果

### 对比分析文件  
- **GRN_Methods_Comparison.xlsx** - 四种方法性能对比表格
  - `Basic_Comparison` 工作表：基本性能对比
  - `Detailed_Comparison` 工作表：详细对比含排序信息

## 四种方法性能基准结果

| 方法 | AUROC | AUPRC | EPR | AUPR-ratio | 性能排序 |
|------|-------|-------|-----|------------|----------|
| **GCN** | **0.7511** | **0.6824** | **0.6919** | **1.3648** | 🥇 第1名 |
| PIDC | 0.6430 | 0.6309 | 0.5869 | 1.2619 | 🥈 第2名 |
| DEEPSEM | 0.4677 | 0.5012 | 0.4605 | 1.0025 | 🥉 第3名 |
| PPCOR | 0.1461 | 0.3424 | 0.1525 | 0.6848 | 第4名 |

*注：基于固定种子模式运行的实际基准测试结果*

## 方法特性和数据预处理

### 1. GCN (图卷积网络)
- **预处理**: 直接加载预训练结果
- **特点**: 利用图结构信息，性能最优
- **数据源**: `methods/GCN/` 文件夹下的结果文件

### 2. DEEPSEM (深度语义嵌入)  
- **预处理**: 矩阵对称化 + 去除自环
  ```matlab
  symmetric_matrix = (raw_matrix + raw_matrix') / 2;
  symmetric_matrix(1:size(symmetric_matrix,1)+1:end) = 0;
  ```
- **特点**: 深度学习方法，需要后处理
- **数据源**: `methods/DEEPSEM/` 文件夹下的邻接矩阵

### 3. PPCOR (偏相关)
- **预处理**: Excel数据加载，复制用于交叉验证
- **特点**: 统计方法，计算简单
- **数据源**: `methods/PPCOR/` 文件夹下的Excel文件

### 4. PIDC (部分信息分解)
- **预处理**: 无特殊处理，直接使用权重矩阵
- **特点**: 信息论方法，所有种子共用同一矩阵
- **数据源**: `methods/PIDC/` 文件夹下的权重矩阵

## 快速开始指南

### 重现基准结果
```matlab
% 生成四种方法对比表格（使用已有基准数据）
create_comparison_results();
```

## calculate_grn_auroc917_10Fold.m 核心功能

### 🎯 **主要功能**
- **多方法支持**: GCN, DEEPSEM, PPCOR, PIDC四种基因调控网络重建方法
- **统一评估基础**: 所有方法基于固定种子训练集的一致数据进行评估
- **性能评估**: AUROC, AUPRC, EPR, AUPR-ratio四种指标
- **交叉验证**: 3折交叉验证确保结果可靠性
- **数据管理**: 自动生成训练集/测试集CSV文件

### 🔧 **配置参数**
```matlab
% 在脚本中配置以下参数
METHOD_TYPE = 'GCN';           % 方法选择: 'GCN', 'DEEPSEM', 'PPCOR', 'PIDC'
USE_FIXED_SEEDS = true;        % true: 固定种子(推荐), false: 随机生成训练/测试集
```

### 🚀 **快速使用指南**

#### 运行单个方法评估
```matlab
% 设置方法和模式
METHOD_TYPE = 'GCN';           % 选择要测试的方法
USE_FIXED_SEEDS = true;        % 使用固定种子保证可重现

% 运行评估
calculate_grn_auroc917_10Fold();
```

#### 批量运行四种方法
```matlab
methods = {'GCN', 'DEEPSEM', 'PPCOR', 'PIDC'};
for i = 1:length(methods)
    METHOD_TYPE = methods{i};
    USE_FIXED_SEEDS = true;
    fprintf('正在运行 %s 方法...\n', METHOD_TYPE);
    calculate_grn_auroc917_10Fold();
end
```

## 性能指标说明

- **AUROC**: ROC曲线下面积 (Area Under ROC Curve)
- **AUPRC**: 精度-召回曲线下面积 (Area Under Precision-Recall Curve)
- **EPR**: 早期精度率 (Early Precision Rate, 召回率=0.1时的精度)
- **AUPR-ratio**: AUPRC与随机基线的比值

## 项目特色与优化成果

### ✅ **已完成优化**
1. **单一脚本设计**: calculate_grn_auroc917_10Fold.m集成所有评估功能
2. **数据文件整理**: 所有数据移入 `datasets/` 文件夹，DEEPSEM文件已精简优化
3. **方法结果分类**: 各方法结果分别存储在 `methods/` 子文件夹
4. **输出文件管理**: 评估结果统一存储在 `results/` 文件夹
5. **临时文件整理**: 临时数据移入 `results/temp_data/` 文件夹
6. **代码精简**: 移除冗余注释，保持核心功能完整
7. **文件优化**: DEEPSEM .mat文件清理，空间节省93.7%（3.8MB减少到258KB）

### 📁 **优化后的文件路径**
- 基因数据: `datasets/prewavelet-k1-hESC.mat`
- 参考网络: `datasets/500_ChIP-seq_hESC-network.csv`  
- 方法结果: `methods/{METHOD_NAME}/`（DEEPSEM文件已精简）
- 评估输出: `results/` 和根目录的结果文件

### 🎯 **核心优势**
- **简单易用**: 只需运行一个主脚本文件
- **统一评估**: 四种方法基于一致的数据基础进行公平比较
- **文件精简**: 数据文件优化，加载速度提升
- **结果完整**: 手动更新实际结果后可生成Excel对比表格

## 可复现性说明

### 评估数据一致性：
- **统一数据基础**: 所有方法使用相同的固定种子训练集生成的数据
- **结果可重现**: 基于固定的训练/测试集分割，确保结果完全可重现
- **方法公平性**: 四种方法在相同数据条件下进行比较

### 已完成的基准测试
- ✅ 四种方法基于固定种子训练集完成评估
- ✅ 基准对比结果已手动更新并保存
- ✅ Excel表格包含详细性能对比和排序信息

### 推荐使用固定种子的原因：
- 结果完全可重现，适用于论文发表
- 保证所有方法使用相同的数据基础
- 与已生成的基准结果保持一致
- 便于研究结果的验证和重现

## 示例结果比较

### 固定种子模式结果示例 (PIDC方法)
| 种子 | AUROC | AUPRC | EPR | AUPR-ratio |
|------|-------|-------|-----|------------|
| 111911480 | 0.4025 | 0.4489 | 0.4167 | 0.8979 |
| 160893627 | 0.3733 | 0.4285 | 0.3333 | 0.8571 |
| ... | ... | ... | ... | ... |
| **平均值** | **0.3691** | **0.4258** | **0.3325** | **0.8515** |

## 注意事项与最佳实践

1. **核心脚本**: 本项目以`calculate_grn_auroc917_10Fold.m`为核心，集成所有功能
2. **文件路径**: 确保所有数据文件位于正确的文件夹中（datasets/, methods/, results/）
3. **方法依赖**: 各方法需要相应的结果文件存在于methods/文件夹中
4. **MATLAB环境**: 建议使用相同的MATLAB版本以确保完全可重现性
5. **内存优化**: DEEPSEM文件已优化，大幅减少内存占用
6. **Excel输出**: create_comparison_results.m会在当前目录生成Excel对比表格

## 项目更新记录

### 2025-09-21 最新版本
- ✅ **核心整合**: 合并为单一主脚本calculate_grn_auroc917_10Fold.m
- ✅ **四种方法**: 完成GCN, DEEPSEM, PPCOR, PIDC固定种子运行
- ✅ **对比分析**: 生成基准对比结果表格 (hESC_k1_methods_comparison.xlsx)
- ✅ **文件优化**: 项目文件组织结构专业化，DEEPSEM文件精简93.7%
- ✅ **文档完善**: 更新README说明文档，明确单脚本架构
- ✅ **代码精简**: 清理冗余注释，保持核心功能完整性

### 🎯 **项目完成状态**
**✨ 项目已优化为单一脚本架构，基准测试完成，可直接用于学术研究和论文发表 ✨**