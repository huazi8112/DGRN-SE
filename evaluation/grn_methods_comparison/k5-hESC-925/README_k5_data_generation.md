# k5基因调控网络数据集生成说明

## 概述
本文档说明了如何为k5基因数据生成随机训练集和测试集样本的过程和结果。

## 生成的文件

### 新创建的脚本文件
- `generate_k5_data.m` - 主要的k5数据生成函数
- `run_generate_k5_data.m` - 运行脚本，调用数据生成函数

### 生成的数据文件
在 `datasets/` 目录中生成了以下文件：

#### 训练标签文件 (10个)
```
train_labels-k5-hESC-seed-208588912.mat
train_labels-k5-hESC-seed-1606329747.mat
train_labels-k5-hESC-seed-554090586.mat
train_labels-k5-hESC-seed-603743146.mat
train_labels-k5-hESC-seed-1177968425.mat
train_labels-k5-hESC-seed-205806490.mat
train_labels-k5-hESC-seed-1718278316.mat
train_labels-k5-hESC-seed-1895777231.mat
train_labels-k5-hESC-seed-1440773101.mat
train_labels-k5-hESC-seed-2143429926.mat
```

#### 测试数据文件 (10个)
```
test_data-k5-hESC-seed-208588912.mat
test_data-k5-hESC-seed-1606329747.mat
test_data-k5-hESC-seed-554090586.mat
test_data-k5-hESC-seed-603743146.mat
test_data-k5-hESC-seed-1177968425.mat
test_data-k5-hESC-seed-205806490.mat
test_data-k5-hESC-seed-1718278316.mat
test_data-k5-hESC-seed-1895777231.mat
test_data-k5-hESC-seed-1440773101.mat
test_data-k5-hESC-seed-2143429926.mat
```

#### 种子记录文件
- `k5_generated_seeds.mat` - 保存了所有生成的随机种子列表

## 数据特征

### 基因数量
- k5数据集包含 **92个基因**

### 网络连接
- **正样本基因对**: 34个
- **负样本基因对**: 34个（与正样本数量保持平衡）

### 交叉验证
- 使用 **3折交叉验证**
- 每折数据在训练集和测试集之间保持平衡

## 生成的随机种子列表
```
208588912
1606329747
554090586
603743146
1177968425
205806490
1718278316
1895777231
1440773101
2143429926
```

## 数据格式说明

### 训练标签文件内容
每个 `train_labels-k5-hESC-seed-*.mat` 文件包含：
- `all_train_labels_mats`: 包含3个训练标签矩阵的cell数组 (92x92的矩阵)
  - 值为1: 正样本连接
  - 值为-1: 负样本连接
  - 值为0: 未标记连接
- `gene_names`: 基因名称列表

### 测试数据文件内容
每个 `test_data-k5-hESC-seed-*.mat` 文件包含：
- `all_test_pairs`: 测试基因对的索引
- `all_test_scores`: 占位符测试分数（随机生成，实际使用时会被方法结果替换）
- `all_test_labels`: 测试标签（1为正样本，0为负样本）
- `gene_names`: 基因名称列表
- `seed`: 对应的随机种子

## 使用方法

### 重新生成数据
如果需要生成更多的k5数据样本，可以运行：
```matlab
% 生成指定数量的随机种子数据
generate_k5_data(N);  % N为要生成的样本数量
```

### 在现有脚本中使用k5数据
可以修改 `calculate_grn_auroc917_10Fold.m` 脚本，将以下部分：
```matlab
load('datasets/prewavelet-k1-hESC.mat','name'); gene_names = name;
```
改为：
```matlab
load('datasets/prewavelet-k5-hESC.mat','name'); gene_names = name;
```

并相应地修改文件名模式中的k1为k5。

## 数据质量验证
- ✅ 所有文件成功生成
- ✅ 正负样本数量平衡
- ✅ 3折交叉验证结构完整
- ✅ 基因名称与k5数据一致
- ✅ 文件格式与k1数据保持兼容

## 注意事项
1. 生成的k5数据使用与k1相同的ground truth网络（500_ChIP-seq_hESC-network.csv）
2. 数据生成逻辑与k1完全一致，确保方法评估的公平性
3. 每个种子对应独立的训练/测试集划分
4. 所有生成的种子都保存在 `k5_generated_seeds.mat` 中供参考

## 下一步工作
现在可以：
1. 使用这些k5数据集训练各种GRN方法
2. 修改现有的评估脚本以支持k5数据
3. 进行k1和k5数据集的性能对比分析