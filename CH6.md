
## 6.1 数据与大数据

### 6.1.1 什么是数?什么是数据？

数和数据是计算机科学和数学中的基本概念。数是表示数量或顺序的符号，而数据则是数或其他符号的集合，用于表示信息。

数据信息的不同形式称之为“模态”，包括：

- 数值类数据，例如结构化的excel表格和SQL文件。
- 文本类数据，例如新闻报道、微博评论、餐饮点评等文字。
- 图像类数据，以一定尺寸的黑白或彩色图像在计算机内存储。
- 音频类数据，例如音乐、电话录音等。
- 信号类数据，例如地震波的波形、电磁波信号、脑电信号等

数据都可以用来数学建模。文本变为数据，只需要做词频统计、TF-IDF、词嵌入等操作就可以“数化”；图像变为数据，因为它在计算机内本身就是以RGB三个通道的大矩阵在存储每个像素点的颜色信息；音频和信号类数据则更为简单，它本身可以视作一个波，用信号与系统的概念和方法也可以对其“数化”。视频数据是图像和音频的融合，没有音频的视频就是由一帧帧图像在时间轴上堆叠才形成的数据。

### 6.1.2 数据与大数据

大数据是指规模巨大、产生速度快、类型多样且蕴含价值的数据集合。这些数据集合通常具有以下四个关键特征，即4V：

1. **Volume（数据量大）**：大数据通常涉及海量的数据，这些数据可能来自各种来源，如社交媒体、传感器、交易记录等。处理这些大规模数据需要特殊的存储和计算能力。
    
2. **Velocity（数据产生和处理速度快）**：大数据不仅量大，而且产生和处理的速度也非常快。数据流可能以实时的方式生成，需要快速的处理和分析能力来及时提取有价值的信息。
    
3. **Variety（数据类型多样）**：大数据包括多种类型的数据，如结构化数据（如数据库中的表格数据）、半结构化数据（如JSON或XML文件）和非结构化数据（如文本、图像、音频和视频）。处理这些多样化的数据需要灵活的数据处理方法。
    
4. **Value（数据价值）**：大数据中蕴含着巨大的价值，但这些价值往往隐藏在海量的数据中。通过有效的数据分析和挖掘，可以从中提取出有价值的信息和知识，帮助企业做出更好的决策，提高效率和创新能力。

数据集合的大小，这个大小可以用多种单位来衡量，包括Byte、KB、MB、GB、TB、PB、EB。
通常场景下的数据规模：
1. GB：描述个人电脑存储数据级别，例如一个典型的电影文件或游戏文件可能占用几个GB的空间
2. TB：描述较大的数据存储设备，例如企业级硬盘或个人云存储服务。
3. PB：描述大型数据中心或大规模数据分析项目的数据量。
4. EB：描述国家级数据存储或全球互联网流量。

在实际应用中，大数据的数量规模可能达到或超过PB甚至EB级别。例如，社交媒体平台每天处理的数据量可能达到数十TB或数百TB，而全球互联网每天产生的数据量可能达到数EB。

面对不同的数据，能够使用最合适的方法最为重要。而判断此方法是否合适，一个根本的衡量就是数据的体量。
小数据有小数据的方法，大数据有大数据的方法。拿着线性回归的那一套去拟合大数据，往往效果不会很好；拿着神经网络去学小数据，学到的东西往往没有意义。

### 6.1.3 数据科学的研究对象

Drew Conway在2010年阐释“数据科学”的时候称：“数据科学是统计学、计算机科学和领域知识的交叉学科”。

大数据科学研究的不仅仅是数据分析，它还包括了：

- 数据的获取和存储：包括爬虫、软件定义存储、硬件存储有关背景知识等。
- 数据的处理：包括分布式计算、并行计算、数据流等知识，以及Hadoop、Spark等大数据框架。
- 数据的分析：包括统计学、数据挖掘与机器学习、计算机视觉、自然语言处理等内容，重在挖掘数据中的模式与知识。
- 数据的管理：现代数据库系统及其架构等内容。
- 数据的应用：数据可视化、数据相关软件的开发、报表分析以及如何将数据挖掘得到的结果还原为实际问题的解决方案。

![[Pasted image 20240724004342.png]]

## 6.2 数据的预处理

### 6.2.1 为什么需要数据预处理


在数据库和数据表中，表头（Header）和字段（Field）是描述数据结构的基本元素。
1. **表头（Header）**：表头通常指的是数据表的第一行或顶部的标题行，它包含了表中每个字段的名称。表头的作用是标识每一列数据的含义，使得数据更易于理解和分析。
2. **字段（Field）**：字段是数据表中的列，每个字段代表一个特定的数据类型或属性。

一个表是否稀疏可以通过以下几个方面来定义：
- **空值比例**：计算每个字段中空值的比例。如果某个字段中空值的比例很高，那么这个字段可能是稀疏的。
- **记录完整性**：检查每条记录（行）中非空字段的数量。如果大多数记录都包含大量的空值，那么这个表可能是稀疏的。
- **数据分布**：分析数据在各个字段中的分布情况。如果某些字段的数据分布非常不均匀，存在大量缺失值，那么这些字段可能是稀疏的。
- 行列比例：如果列数超过了行数的1/2就可以说是有些稀疏了，如果列数是行数的3倍那它就是严重稀疏的数据。

属性（或特征）可以根据其取值的性质分为离散属性和连续属性。这两种属性类型在数据分析和建模过程中具有不同的处理方法和应用场景。
1. **离散属性（Discrete Attribute）**：
    - **定义**：离散属性是指其取值是可数的、有限个数的属性。离散属性的取值通常是整数或分类标签。
    - **示例**：
        - 性别：男、女（分类标签）
        - 学历：小学、初中、高中、大学（分类标签）
    - **处理方法**：离散属性通常可以通过编码（如独热编码、标签编码）转换为数值形式，以便于机器学习模型的处理。
        
2. **连续属性（Continuous Attribute）**：
    - **定义**：连续属性是指其取值在某个区间内是连续的、不可数的属性。连续属性的取值通常是实数。
    - **示例**：
        - 年龄：0.5, 1, 1.5, 2, 2.5, ...（实数）
        - 身高：150.5, 160.3, 170.1, ...（实数）
    - **处理方法**：连续属性可以直接用于模型训练，但有时需要进行归一化或标准化处理，以确保不同属性之间的数值范围一致。
在实际数据分析中，区分离散属性和连续属性非常重要，因为这会影响到数据预处理、特征选择和模型构建的策略。例如，在构建回归模型时，连续属性可以直接作为输入特征，而离散属性可能需要先进行编码转换。在分类问题中，离散属性和连续属性的处理方法也会有所不同。

### 6.2.2 使用pandas处理数据的基础

数据处理是数据分析和数据科学工作流程中的关键步骤。在实际操作中，数据经常会出现空缺、重复和一些异常记录。以下是对这些问题的处理方法：

1. **重复数据处理**：
   对于重复数据，直接将其删除是常见的做法。但在删除之前，需要确认这些重复数据是否是由于数据录入错误或其他原因造成的，确保删除操作不会影响数据的完整性和分析结果。

2. **缺失数据处理**：
   - **缺失率较低（5%以内）**：如果缺失的数据项占比较少，且这些数据项对整体分析影响不大，可以选择直接删除这些行。
   - **缺失率适中（5%-20%）**：如果缺失率稍微高一点，可以考虑使用填充方法。常见的填充方法包括使用常数填充（如0或-9999等特殊值）、均值填充（使用该列的平均值填充）、中位数填充、众数填充等。此外，还可以使用插值方法，如线性插值、多项式插值等，根据数据的趋势和模式进行填充。
   - **缺失率较高（20%-40%）**：当缺失率进一步增加时，简单的填充方法可能不再适用。这时可以考虑使用更复杂的预测方法，如机器学习算法（如K-近邻算法、随机森林、支持向量机等）来预测并填充缺失数据。
   - **缺失率极高（50%以上）**：如果一行数据有超过一半的数据项是缺失的，且这些数据项对分析至关重要，那么可能需要考虑删除这一列。但在做出这一决定之前，应仔细评估删除该列对分析结果的影响，并考虑是否有其他替代方法可以保留这些数据。

3. **异常记录处理**：
   异常记录可能是由于数据录入错误、测量误差或其他原因造成的。处理异常记录时，首先需要识别出这些异常值，然后根据具体情况进行处理。常见的处理方法包括删除异常值、使用统计方法（如截尾均值）进行修正、或者使用数据转换（如对数转换）来减少异常值的影响。

在处理数据时，应始终保持谨慎，确保每一步操作都有明确的理由，并且不会对数据的完整性和分析结果造成负面影响。同时，应记录每一步数据处理的过程，以便在后续分析中进行追溯和验证。

将教程中提到的pandas处理数据基本方式代码执行一遍，加深理解。

```python
import pandas as pd
import numpy as np

# 创建一个数据框 DataFrame
data = {
    'animal': ['cat', 'cat', 'snake', 'dog', 'dog', 'cat', 'snake', 'cat', 'dog', 'dog'],
    'age': [2.5, 3, 0.5, np.nan, 5, 2, 4.5, np.nan, 7, 3],
    'visits': [1, 3, 2, 3, 2, 3, 1, 1, 2, 1],
    'priority': ['yes', 'yes', 'no', 'yes', 'no', 'no', 'no', 'yes', 'no', 'no']
}
labels = ['a', 'b', 'c', 'd', 'e', 'f', 'g', 'h', 'i', 'j']
df = pd.DataFrame(data, index=labels)

# 显示该 DataFrame 及其数据相关的基本信息
print(df.describe())

# 返回 DataFrame df 的前5列数据
print(df.head(5))

# 从 DataFrame df 选择标签列为 animal 和 age 的列
print(df[['animal', 'age']])

# 在 [3, 4, 8] 行中，列为 ['animal', 'age'] 的数据
print(df.loc[['d', 'e', 'i'], ['animal', 'age']])

# 选择列为 visits 中等于3的行
print(df.loc[df['visits'] == 3, :])   # 教程语句
print(df[df['visits'] == 3])          # 优化 ，使用df[...]在简单情况下更简洁

# 选择 age 为缺失值的行
print(df.loc[df['age'].isna(), :])    # 教程语句
print(df[df['age'].isna()])           # 优化 ，使用df[...]在简单情况下更简洁

# 选择 animal 是 cat 且 age 小于 3 的行
print(df.loc[(df['animal'] == 'cat') & (df['age'] < 3), :])  # 教程语句
print(df[(df['animal'] == 'cat') & (df['age'] < 3)])         # 优化 ，使用df[...]在简单情况下更简洁
 
# 选择 age 在 2 到 4 之间的数据（包含边界值）
print(df.loc[(df['age'] >= 2) & (df['age'] <= 4), :])   # 教程语句
print(df[(df['age'] >= 2) & (df['age'] <= 4)])          # 优化 ，使用df[...]在简单情况下更简洁

# 将 'f' 行的 age 改为 1.5
df.loc['f', 'age'] = 1.5     # 教程语句
df.at['f', 'age'] = 1.5      # at 在修改单个值时更快。
print(df)

# 对 visits 列的数据求和
print(df['visits'].sum())

# 计算每种 animal age 的平均值
print(df.groupby('animal')['age'].mean())
```
在执行时发现有优化点
1. 直接使用 `df[...]` 代替 `df.loc[...]`，因为 `df[...]` 在简单情况下更简洁
2. 使用 `df.at['f', 'age'] = 1.5` 代替 `df.loc['f', 'age'] = 1.5`，因为 `at` 在修改单个值时更快

### 6.2.3 使用pandas处理数据的进阶


```python
import pandas as pd
import numpy as np

# (1) 创建 pandas dataframe
df = pd.DataFrame({
    'From_To': ['LoNDon_paris', 'MAdrid_miLAN', 'londON_StockhOlm', 'Budapest_PaRis', 'Brussels_londOn'],
    'FlightNumber': [10045, np.nan, 10065, np.nan, 10085],
    'RecentDelays': [[23, 47], [], [24, 43, 87], [13], [67, 32]],
    'Airline': ['KLM(!)', '<Air France> (12)', '(British Airways. )', '12. Air France', '"Swiss Air"']
})

#DataFrame指定索引，以便更好地管理和操作数据。
#df = pd.DataFrame({
#    'From_To': ['LoNDon_paris', 'MAdrid_miLAN', 'londON_StockhOlm', 'Budapest_PaRis', 'Brussels_londOn'],
#    'FlightNumber': [10045, np.nan, 10065, np.nan, 10085],
#    'RecentDelays': [[23, 47], [], [24, 43, 87], [13], [67, 32]],
#    'Airline': ['KLM(!)', '<Air France> (12)', '(British Airways. )', '12. Air France', '"Swiss Air"']
#}, index=range(1, 6))


print("1. 创建df")
print(df)

# (2) FlightNumber列中有某些缺失值，缺失值常用nan表示，请在该列中添加10055与10075填充该缺失值。
df['FlightNumber'] = df['FlightNumber'].interpolate().astype(int)
print("2. 添加缺失值")
print(df)
# (3) 由于列From_To 代表从地点A到地点B，因此可以将这列拆分成两列，并赋予为列From与To。
temp = df['From_To'].str.split("_", expand=True)
temp.columns = ['From', 'To']
print("3. 拆分from to")
print(temp)
# (4) 将列From和To转化成只有首字母大写的形式。
temp['From'] = temp['From'].str.capitalize()
temp['To'] = temp['To'].str.capitalize()
print("4. 首字母大写 from to")
print(temp)
# (5) 将列From_To从df中去除，并把列From和To添加到df中
df.drop('From_To', axis=1, inplace=True)
df[['From', 'To']] = temp             # 教材方法
df = pd.concat([df, temp], axis=1)    # 使用`pd.concat`代替`_append`**：`_append`方法在较新的Pandas版本中已被弃用，建议使用`pd.concat`。
print("5. 删除from_to，添加From和To")
print(df)
# (6) 清除列中的特殊字符，只留下航空公司的名字。
df['Airline'] = df['Airline'].str.extract(r'([a-zA-Z\s]+)', expand=False).str.strip()
print("6. 只保留航空公司名字")
print(df)
# (7) 在 RecentDelays 列中，值已作为列表输入到 DataFrame 中。我们希望每个第一个值在它自己的列中，每个第二个值在它自己的列中，依此类推。如果没有第 N 个值，则该值应为 NaN。将 Series 列表展开为名为 的 DataFrame delays，重命名列delay_1，delay_2等等，并将不需要的 RecentDelays 列替换df为delays。
delays = df['RecentDelays'].apply(pd.Series)
delays.columns = ['delay_%s' % i for i in range(1, len(delays.columns) + 1)]
df = df.drop('RecentDelays', axis=1).join(delays, how='left')

#也可以通过两句，完成教程上的join作用。
#df.drop('RecentDelays', axis=1, inplace=True)
#df = df.join(delays, how='left')
print("7. 替换为delays后")

# 设置行宽
pd.set_option('display.width', 1000)
#使用 to_string 方法输出 DataFrame，设置 line_width 为一个较大的值
#print(df.to_string(line_width=100))
#获取当前的行宽设置
current_line_width = pd.get_option('display.width')
print(f"Current line width: {current_line_width}")
print(df)
# (8) 将delay_i列的控制nan都填为自身的平均值。
for i in range(1, 4):
    df[f'delay_{i}'] = df[f'delay_{i}'].fillna(np.mean(df[f'delay_{i}']))
    #代码等价，都用于将 `delay_{i}` 列中的 `NaN` 值填充为该列的平均值
    #df[f'delay_{i}'] = df[f'delay_{i}'].fillna(df[f'delay_{i}'].mean())
print("8. 控制nan都填为自身的平均值")
print(df)
# (9) 在df中增加一行，值与FlightNumber=10085的行保持一致。
df = df._append(df.loc[df['FlightNumber'] == 10085, :], ignore_index=True)

#使用 `pd.concat` 替代 `_append`，这样可以更清晰地表示行的添加操作
#new_row = df[df['FlightNumber'] == 10085].copy()
#df = pd.concat([df, new_row], ignore_index=True)

print("9. 在df中增加一行，值与FlightNumber=10085的行保持一致")
print(df)
# (10) 对df进行去重，由于df添加了一行的值与FlightNumber=10085的行一样的行，因此去重时需要去掉。
df = df.drop_duplicates()

# 打印最终的 DataFrame
print("10. df去重")
print(df)
```

优化点：
1. 使用 `pd.concat` 替代 `_append`，这样可以更清晰地表示行的添加操作。    

**`df[f'delay_{i}'].fillna(df[f'delay_{i}'].mean())`** 和 **`df[f'delay_{i}'].fillna(np.mean(df[f'delay_{i}']))`**却别：
这两行代码在功能上是等价的，它们都用于将 `delay_{i}` 列中的 `NaN` 值填充为该列的平均值。然而，它们在实现上有细微的差别。

1. **`df[f'delay_{i}'].fillna(df[f'delay_{i}'].mean())`**:
    
    - 这行代码使用了 Pandas 的 `mean()` 方法。
        
    - `df[f'delay_{i}'].mean()` 计算 `delay_{i}` 列的平均值，并且 `fillna()` 方法将 `NaN` 值替换为这个平均值。
        
    - 这种方法是 Pandas 特有的，利用了 Pandas 的 Series 对象的 `mean()` 方法。
        
2. **`df[f'delay_{i}'].fillna(np.mean(df[f'delay_{i}']))`**:
    
    - 这行代码使用了 NumPy 的 `mean()` 函数。
        
    - `np.mean(df[f'delay_{i}'])` 计算 `delay_{i}` 列的平均值，并且 `fillna()` 方法将 `NaN` 值替换为这个平均值。
        
    - 这种方法是 NumPy 特有的，利用了 NumPy 的 `mean()` 函数。
        

在实际应用中，这两种方法的效果是相同的，因为 Pandas 的 `mean()` 方法实际上是调用了 NumPy 的 `mean()` 函数。因此，选择哪种方法主要取决于个人偏好和代码风格。

总结：

- `df[f'delay_{i}'].fillna(df[f'delay_{i}'].mean())` 更符合 Pandas 的风格，直接使用 Pandas 的方法。
    
- `df[f'delay_{i}'].fillna(np.mean(df[f'delay_{i}']))` 更符合 NumPy 的风格，直接使用 NumPy 的函数。
    

两者在功能上没有差别，选择其中一种即可。


### 6.2.4 数据的规约

因为实际应用中数据的分布可能是有偏的，量纲影响和数值差异可能会比较大。因此数据通常需要规约。规约是为了形成对数据的更高效表示，学习到更好的模型。它会保留数据的原始特征，但对极端值、异常值等会比较敏感。教程中介绍两个比较典型的规约方式：min-max规约和Z-score规约。

在数据预处理过程中，归一化（Normalization）是一种常见的操作，用于将数据缩放到一个特定的范围内。

min-max规约的表达式形如： $$ {x_{new}} = \frac{{x - \min (x)}}{{\max (x) - \min (x)}} \tag{6.2.1} $$ 这一操作的目的是为了消除量纲影响，所有的属性都被规约到[0,1]的范围内，数据的偏差不会那么大。但是如果出现异常值，比如非常大的数值，那么这个数据的分布是有偏的。为了对数据的分布进行规约，还会使用到另一个常用的方法就是Z-score规约（将数据转换为均值为 0，标准差为 1 的分布。公式如下：）： $$ {x_{new}} = \frac{{x - \bar x}}{{std(x)}} \tag{6.2.2} $$ 本质上，一列数据减去其均值再除以标准差，如果这一列数据近似服从正态分布，这个过程就是化为标准正态分布的过程。Z-score规约和min-max规约往往不是二者取其一，有时候两个可以组合起来用。除此以外，还有很多的规约方法，但是这两种最为常用。若使用Python实现起来也非常简单，教材中并未提供，自己实现如下

```python
#min-max规约
import numpy as np

def min_max_normalize(data):
    min_val = np.min(data)
    max_val = np.max(data)
    return (data - min_val) / (max_val - min_val)

# 示例数据
data = np.array([1, 2, 3, 4, 5])
normalized_data = min_max_normalize(data)
print(normalized_data)
```

```python
#Z-score规约
import numpy as np

def z_score_normalize(data):
    mean = np.mean(data)
    std = np.std(data)
    return (data - mean) / std

# 示例数据
data = np.array([1, 2, 3, 4, 5])
normalized_data = z_score_normalize(data)
print(normalized_data)
```

差资料发现有scikit-learn库完成了实现，可以直接使用。
```python
from sklearn.preprocessing import MinMaxScaler
import numpy as np

# 示例数据
data = np.array([[1, 2, 3], [4, 5, 6], [7, 8, 9]])

# 创建 MinMaxScaler 对象
scaler = MinMaxScaler()

# 归一化数据
normalized_data = scaler.fit_transform(data)
print(normalized_data)
```

```python
from sklearn.preprocessing import StandardScaler
import numpy as np

# 示例数据
data = np.array([[1, 2, 3], [4, 5, 6], [7, 8, 9]])

# 创建 StandardScaler 对象
scaler = StandardScaler()

# 标准化数据
normalized_data = scaler.fit_transform(data)
print(normalized_data)
```

备注：可以使用pip install scikit-learn 安装scikit-learn库。

##  6.3 常见的统计分析模型

### 6.3.1 回归分析与分类分析
回归分析与分类分析都是一种基于统计模型的统计分析方法。它们都研究因变量（被解释变量）与自变量（解释变量）之间存在的潜在关系，并通过统计模型的形式将这些潜在关系进行显式的表达。不同的是，回归分析中因变量是连续变量，如工资、销售额；而分类分析中因变量是属性变量，如判断邮件“是or否”为垃圾邮件。下面，使用几个简单的例子，说明回归分析与分类分析在数学建模中的应用。

（1）回归分析：在学生刚入大学时，大学通常会举办一个大学入学考试，该成绩虽然没什么用，但是能让刚入学的学生保持持续学习的警示。现在，我们想分析大学成绩GPA是否与入学成绩以及高考成绩有关？

```python
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats
import seaborn as sns
from IPython.display import display
import statsmodels.api as sm

# 加载数据
gpa1=pd.read_stata('./data/gpa1.dta')

# 在数据集中提取自变量（ACT为入学考试成绩、hsGPA为高考成绩）
X1=gpa1.ACT
X2=gpa1[['ACT','hsGPA']]
# 提取因变量
y=gpa1.colGPA

# 为自变量增添截距项
X1=sm.add_constant(X1)
X2=sm.add_constant(X2)
display(X2)


# 拟合两个模型
gpa_lm1=sm.OLS(y,X1).fit()
gpa_lm2=sm.OLS(y,X2).fit()

# 输出两个模型的系数与对应p值
p1=pd.DataFrame(gpa_lm1.pvalues,columns=['pvalue'])
c1=pd.DataFrame(gpa_lm1.params,columns=['params'])
p2=pd.DataFrame(gpa_lm2.pvalues,columns=['pvalue'])
c2=pd.DataFrame(gpa_lm2.params,columns=['params'])
display(c1.join(p1,how='right'))
display(c2.join(p2,how='right'))
```

（2）分类分析：ST是我国股市特有的一项保护投资者利于的决策，当上市公司因财务状况不佳导致投资者难以预测其前景时，交易所会标记该公司股票为ST，并进行一系列限制措施。我们想研究被ST的公司其背后的因素，并尝试通过利用公司的财务指标提前预测某上市公司在未来是否会被ST，是一件很有意义的举措。而在这项任务中，因变量就是公司是否会被ST。该例中自变量是一些财务指标，如ARA、ASSET等

```python
# 加载基础包
import pandas as pd
import numpy as np
import statsmodels.api as sm
from scipy import stats

# 读取数据
ST=pd.read_csv('./data/ST.csv')
ST.head()

st_logit=sm.formula.logit('ST~ARA+ASSET+ATO+ROA+GROWTH+LEV+SHARE',data=ST).fit()
print(st_logit.summary())
```

### 6.3.2 假设检验

假设检验是统计分析中重要的一环。在数学建模中，我们既能通过假设检验对数据进行探索性的信息挖掘，以给予我们选择模型充分且客观的依据；又能在建模完成后，通过特定的假设检验验证模型的有效性。

假设检验是统计学中用于检验关于总体参数的假设的一种方法。它通过样本数据来推断总体参数是否符合某个假设。假设检验通常包括以下几个步骤：

1. **提出假设**：
   - **原假设（H0）**：通常是关于总体参数的一个默认或中性假设。
   - **备择假设（H1或Ha）**：与原假设相对立的假设，通常是我们希望证明的假设。

2. **选择显著性水平（α）**：
   - 显著性水平是我们在进行假设检验时愿意接受的犯第一类错误的概率，通常设定为0.05（5%）或0.01（1%）。

3. **选择合适的检验统计量**：
   - 根据研究问题和数据类型选择合适的检验统计量，例如t统计量、z统计量、F统计量等。

4. **计算检验统计量的值**：
   - 使用样本数据计算检验统计量的具体值。

5. **确定拒绝域**：
   - 根据显著性水平和检验统计量的分布，确定拒绝原假设的区域（拒绝域）。

6. **做出决策**：
   - 比较计算得到的检验统计量值与拒绝域的临界值，如果检验统计量值落在拒绝域内，则拒绝原假设，否则不拒绝原假设。

7. **计算p值**：
   - p值是观察到的数据在原假设为真时发生的概率。如果p值小于显著性水平（α），则拒绝原假设。

8. **得出结论**：
   - 根据决策和p值，得出关于原假设的结论，并解释其统计意义和实际意义。

假设检验的常见类型包括：

- **单样本t检验**：检验单个样本的均值是否等于某个特定值。
- **独立样本t检验**：检验两个独立样本的均值是否有显著差异。
- **配对样本t检验**：检验两个相关样本的均值是否有显著差异。
- **卡方检验**：检验两个分类变量之间的独立性或拟合优度。
- **方差分析（ANOVA）**：检验三个或更多组的均值是否有显著差异。

假设检验是统计推断的重要工具，广泛应用于科学研究、质量控制、市场调查等领域。

总结一下：这种根据样本信息与已知信息，对一个描述总体性质的命题进行“是或否”的检验与回答，就是假设检验的本质。即：假设检验验证的不是样本本身的性质，而是样本所在总体的性质。

假设检验大体上可分为两种：参数假设检验与非参数假设检验。若假设是关于总体的一个参数或者参数的集合，则该假设检验就是参数假设检验，刚刚的例子的假设是关于总体均值的，均值是参数，因此这是一个参数假设检验；若假设不能用一个参数集合来表示，则该假设检验就是非参数假设检验，一个典型就是正态性检验。

（1）正态性检验：于参数检验比非参数检验更灵敏，因此一旦数据是正态分布的，我们应该使用参数检验，此时对数据进行正态性检验就非常有必要了。在这里，我们提供了三种方法对帮助大家判断数据的正态性：可视化判断-正态分布概率图；Shapiro-Wilk检验；D'Agostino's K-squared检验。

```python
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats

# 生成1000个服从正态分布的数据
data_norm = stats.norm.rvs(loc=10, scale=10, size=1000)

# 生成1000个服从卡方分布的数据
data_chi = stats.chi2.rvs(df=2, loc=3, size=1000)

# 画出两个概率图
fig = plt.figure(figsize=(12, 6))

# 正态分布数据的概率图
ax1 = fig.add_subplot(1, 2, 1)
plot1 = stats.probplot(data_norm, plot=ax1)
ax1.set_title('Normal Distribution Probability Plot')
ax1.set_xlabel('Theoretical Quantiles')
ax1.set_ylabel('Ordered Values')

# 卡方分布数据的概率图
ax2 = fig.add_subplot(1, 2, 2)
plot2 = stats.probplot(data_chi, plot=ax2)
ax2.set_title('Chi-Square Distribution Probability Plot')
ax2.set_xlabel('Theoretical Quantiles')
ax2.set_ylabel('Ordered Values')

plt.tight_layout()
plt.show()
```

![[Pasted image 20240724081645.png]]

可以看到，正态性数据在正态分布概率图中十分接近直线y=x，而卡方分布数据则几乎完全偏离了该直线。可见，概率图可视化确实可以起到初步判断数据正态性的作用。实际应用中，由于数据的复杂性，仅使用一种方法判断正态性有可能产生一定的误差，因此我们通常同时使用多种方法进行判断。如果不同方法得出的结论不同，此时就需要仔细观察数据的特征，寻找结果不一致的原因。如：若Shapiro-Wilk test显著（非正态），D'Agostino's K-squared test不显著（正态），则有可能是因为样本量较大，或者样本中存在重复值现象，如果事实确实如此，那么我们就应该采纳D'Agostino's K-squared test的结论而非Shapiro-Wilk test的结论。（在这里，我们假设数据服从正态分布，p<0.05则拒绝假设，换个说法：p<0.05数据不服从正态分布，如果p>=0.05说明没有证据说明数据不服从正态分布）



```python
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats
from typing import List

def check_normality(data: np.ndarray, show_flag: bool=True) -> List[float]:
    """
    输入参数
    ----------
    data : numpy数组或者pandas.Series
    show_flag : 是否显示概率图
    Returns
    -------
    两种检验的p值；概率图
    """

    if show_flag:
        _ = stats.probplot(data, plot=plt)
        plt.title('Normal Q-Q Plot')
        plt.show()

    pVals = pd.Series(dtype='float64')
    
    # D'Agostino's K-squared test
    if len(data) >= 8:  # D'Agostino's K-squared test requires at least 8 samples
        _, pVals['Omnibus'] = stats.normaltest(data)
    else:
        pVals['Omnibus'] = np.nan
        print("D'Agostino's K-squared test requires at least 8 samples.")

    # Shapiro-Wilk test
    if len(data) <= 5000:  # Shapiro-Wilk test is reliable for samples up to 5000
        _, pVals['Shapiro-Wilk'] = stats.shapiro(data)
    else:
        pVals['Shapiro-Wilk'] = np.nan
        print("Shapiro-Wilk test is reliable for samples up to 5000.")

    print(f'数据量为{len(data)}的数据集正态性假设检验的结果 : ----------------')
    print(pVals)
    return pVals.tolist()

# 示例数据
data_small = stats.norm.rvs(0, 1, size=30)  # 小样本正态性数据集
data_large = stats.norm.rvs(0, 1, size=6000)  # 大样本正态性数据集

# 检查正态性
check_normality(data_small, show_flag=True)
check_normality(data_large, show_flag=True)
```

## 6.4 数据可视化

数据可视化。

首先，我们先来探讨下“可视化”与“数据可视化”的联系与区别。可视化和数据可视化其实都旨在使用图表去表达观点，而数据可视化更加强调使用可视化的图表去表达数据中的信息，如数据分析中的结论。一个注重视觉的观感，另一个在注重观感的同时表达数据结论；

其次，数据可视化在一般情况下可以分为：在分析过程中的数据可视化与分析结果表达中的数据可视化。分析过程中的数据可视化强调辅助分析，即图表不是很在意观感如何，只要自己能看懂，自己从图表中得到有用的结论并辅助分析的流程其实就可以了。而分析结果表达中的数据可视化强调在阅读数据分析结论的人能更好地知道分析结论是什么，因此相对于分析过程中的数据可视化来说更加美观、表达的信息更全面

什么才能称得上是一个好的数据可视化图表呢？

- 图表展示的信息全面且无歧义
- 图表表达的信息越多、越全面越好
- 通俗易懂，不能太专业

```python
import numpy as np 
import pandas as pd 
import matplotlib.pyplot as plt 
%matplotlib inline 
plt.rcParams['font.sans-serif']=['SimHei','Songti SC','STFangsong']
plt.rcParams['axes.unicode_minus'] = False  # 用来正常显示负号
import seaborn as sns

df = pd.DataFrame({
    'variable': ['gender', 'gender', 'age', 'age', 'age', 'income', 'income', 'income', 'income'],
    'category': ['Female', 'Male', '1-24', '25-54', '55+', 'Lo', 'Lo-Med', 'Med', 'High'],
    'value': [60, 40, 50, 30, 20, 10, 25, 25, 40],
})
df['variable'] = pd.Categorical(df['variable'], categories=['gender', 'age', 'income'])
df['category'] = pd.Categorical(df['category'], categories=df['category'])
# 堆叠柱状图
from plotnine import *
(
    ggplot(df, aes(x='variable', y='value', fill='category'))+
    geom_col()
)
```


### 6.4.1 Python 三大数据可视化工具库

#### 6.4.1.1 Matplotlib

Matplotlib正如其名，脱胎于著名的建模软件Matlab，因此它的设计与Matlab非常相似，提供了一整套和Matlab相似的命令API，适合交互式制图。


```python
import numpy as np
import matplotlib.pyplot as plt

# 创建数据
# 使用 np.linspace 生成从 -2π 到 2π 的 100 个均匀分布的点
x = np.linspace(-2*np.pi, 2*np.pi, 100)
# 计算这些点的正弦值
y = np.sin(x)

# 创建图形
# 设置图形大小为 8x6 英寸
plt.figure(figsize=(8, 6))

# 绘制散点图
# 使用 scatter 函数绘制散点图，x 和 y 分别为 x 轴和 y 轴的数据
plt.scatter(x=x, y=y)

# 添加标签和标题
# 设置 x 轴标签为 'x'
plt.xlabel('x')
# 设置 y 轴标签为 'y'
plt.ylabel('y')
# 设置图形的标题为 'y = sin(x)'
plt.title('y = sin(x)')

# 显示图形
# 使用 show 函数显示绘制的图形
plt.show()
```

![[Pasted image 20240725013004.png]]

Matplotlib
优点是非常简单易懂，而且能绘制复杂图表
缺点也是十分明显的，如果绘制复杂图表的时候一步一步地绘制，代码量还是十分巨大的。
#### 6.4.1.2 Seaborn

Seaborn主要用于统计分析绘图的，它是基于Matplotlib进行了更高级的API封装。Seaborn比matplotlib更加易用，尤其在统计图表的绘制上，因为它避免了matplotlib中多种参数的设置。Seaborn与matplotlib关系，可以把Seaborn视为matplotlib的补充。

注：pip install seaborn  可安装seaborn

```python
import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

# 准备数据
x = np.linspace(-10, 10, 100)
y = 2 * x + 1 + np.random.randn(100)  # 生成带有噪声的线性数据
df = pd.DataFrame({'x': x, 'y': y})  # 将数据转换为DataFrame

# 使用Seaborn绘制带有拟合直线效果的散点图
sns.lmplot(x="x", y="y", data=df)

# 添加标题和标签
plt.title('Scatter Plot with Linear Regression Fit')
plt.xlabel('X-axis')
plt.ylabel('Y-axis')

# 显示图形
plt.show()
```

![[Pasted image 20240725014247.png]]


Seaborn 相对于 Matplotlib 的一些优势：
1. 高级接口和美观的默认样式
- **默认样式**：Seaborn 提供了更加美观和现代的默认样式，使得生成的图表更加吸引人。
- **高级接口**：Seaborn 提供了更高层次的接口，可以更方便地创建复杂的统计图表，如分类图、热图、分布图等。
2. 内置统计功能
- **统计图表**：Seaborn 内置了许多统计图表，如回归图、分布图、分类图等，可以轻松地进行数据分析和可视化。
- **自动拟合**：Seaborn 可以自动进行线性回归拟合、核密度估计等统计操作，简化了数据分析的步骤。
3. 数据集导向的API
- **数据集导向**：Seaborn 的 API 设计更加面向数据集，可以更方便地处理 DataFrame 数据，简化了数据准备和绘图的流程。 
- **内置数据集**：Seaborn 提供了一些内置的数据集，方便用户进行快速测试和学习。
4. 颜色调色板
- **颜色调色板**：Seaborn 提供了丰富的颜色调色板，可以轻松地创建色彩协调的图表。
- **颜色映射**：Seaborn 支持更高级的颜色映射，可以更好地展示数据的层次和关系。
5. 集成 Matplotlib
- **兼容 Matplotlib**：Seaborn 建立在 Matplotlib 之上，可以与 Matplotlib 的 API 兼容，用户可以在 Seaborn 图表上进一步使用 Matplotlib 的功能进行定制。

#### 6.4.1.3 Plotnine

Plotnine可以说是ggplot2在Python上的移植版，使用的基本语法与R语言ggplot2语法“一模一样”。

注：pip install plotnine  可安装plotnine

```python
import numpy as np
import pandas as pd
from plotnine import ggplot, aes, geom_point, geom_smooth, labs

# 准备数据
x = np.linspace(-10, 10, 100)
y = 2 * x + 1 + np.random.randn(100)  # 生成带有噪声的线性数据
df = pd.DataFrame({'x': x, 'y': y})  # 将数据转换为DataFrame

# 使用 plotnine 绘制散点图并添加线性回归拟合线
p = (
    ggplot(df, aes(x='x', y='y')) +
    geom_point(color='blue') +
    geom_smooth(method='lm', color='red') +
    labs(title='Scatter Plot with Linear Regression Fit',
         x='X-axis',
         y='Y-axis')
)

# 显示图形
p.show()
```
备注：考虑后续版本的兼容性，将print(p1)  改为 p.show() 

![[Pasted image 20240725015000.png]]


Plotnine的绘图逻辑是：一句话一个图层。因此，在Plotnine中少量的代码就能画图非常漂亮的图表，而且可以画出很多很复杂的图表，就类似于PhotoShp能轻松画出十分复杂的图但是PPT需要大量时间也不一定能达到同样的效果。

Plotnine具有ggplot2的图层特性，但是由于开发时间较晚，目前这个工具包还有一些缺陷，其中最大的缺陷就是：没有实现除了直角坐标以外的坐标体系，如：极坐标。因此，Plotnine无法绘制类似于饼图、环图等图表。为了解决这个问题，在绘制直角坐标系的图表时，我们可以使用Plotnine进行绘制，当涉及极坐标图表时，我们使用Matplotlib和Seaborn进行绘制。有趣的是，Matplotlib具有ggplot风格，可以通过设置ggplot风格绘制具有ggplot风格的图表。

```python
plt.style.use("ggplot")   #风格使用ggplot
```

但是值得注意的是，这里所说的绘制ggplot风格，是看起来像ggplot表格，但是实际上Matplotlib还是不具备图层风格。

```python
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# 使用 ggplot 风格
plt.style.use('ggplot')

# 准备数据
x = np.linspace(-10, 10, 100)
y = 2 * x + 1 + np.random.randn(100)  # 生成带有噪声的线性数据

# 创建图形和轴对象
fig, ax = plt.subplots()

# 绘制散点图
ax.scatter(x, y, color='blue', label='Data Points')

# 添加线性回归拟合线
ax.plot(x, 2 * x + 1, color='red', label='Linear Regression Fit')

# 添加图例
#ax.legend()

# 添加标题和标签
ax.set_title('Scatter Plot with Linear Regression Fit')
ax.set_xlabel('X-axis')
ax.set_ylabel('Y-axis')

# 显示图形
plt.show()
```

![[Pasted image 20240725015528.png]]
上图就是ggplot 风格的Matplotlib图形。
### 6.4.2 基本图标Quick Start

#### 6.4.2.1 类别型图表

类别型图表一般表现为：X类别下Y数值之间的比较，因此类别型图表往往包括：X为类别型数据、Y为数值型数据。类别型图表常常有：柱状图、横向柱状图（条形图）、堆叠柱状图、极坐标的柱状图、词云、雷达图、桑基图等等。

#### 6.4.2.2 关系型图表

关系型图表一般表现为：X数值与Y数值之间的关系，如：是否是线性关系、是否有正向相关关系等等。一般来说，关系可以分为：数值型关系、层次型关系和网络型关系。

#### 6.4.2.3 分布型图表

所谓数据的分布，其实就是数据在哪里比较密集，那里比较稀疏，描述数据的密集或者稀疏情况实际上可以用频率或者概率。

#### 6.4.2.4 时间序列型图表


## 6.5 插值模型

### 6.5.1 线性插值法

线性插值对两个点中的解析式是按照线性方程来建模。比如我们得到的原始数据列{y}和数据的下标{x}，这里数据下标x可能并不是固定频率的连续取值而是和y一样存在缺失的。给定了数据点(xk,yk)和(xk+1,yk+1)，需要对两个点之间构造直线进行填充。很显然，根据直线的点斜式方程，这个直线解析式为：
$$
{L_1}(x) = {y_k} + \frac{{{y_{k + 1}} - {y_k}}}{{{x_{k + 1}} - {x_k}}}(x - {x_k})   \tag{6.5.1}
$$
按照这个方程形式对空缺的(x,y)处进行填充就可以完成插值过程。
```python
import numpy as np
#数据准备
X = np.arange(-2*np.pi, 2*np.pi, 1) # 定义样本点X，从-pi到pi每次间隔1
Y = np.sin(X) # 定义样本点Y，形成sin函数
new_x = np.arange(-2*np.pi, 2*np.pi, 0.1) # 定义插值点
# 进行样条插值
import scipy.interpolate as spi
# 进行一阶样条插值
ipo1 = spi.splrep(X, Y, k=1)  # 样本点导入，生成参数
iy1 = spi.splev(new_x, ipo1)  # 根据观测点和样条参数，生成插值
```

### 6.5.2 三次样条插值

三次样条插值是一种非常自然的插值方法。它将两个数据点之间的填充模式设置为三次多项式。它假设在数据点(xk,yk)和(xk+1,yk+1)之间的三次式叫做Ik，那么这一组三次式需要满足条件：
$$
{a_i}x_i^3 + {b_i}x_i^2 + {c_i}{x_i} + {d_i} = {a_{i + 1}}x_{i + 1}^3 + {b_{i + 1}}x_{i + 1}^2 + {c_{i + 1}}{x_{i + 1}} + {d_{i + 1}}   \tag{6.5.2}
$$
$$
3{a_i}x_i^2 + 2{b_i}{x_i} + {c_i} = 3{a_{i + 1}}x_{i + 1}^2 + 2{b_{i + 1}}{x_{i + 1}} + {c_{i + 1}} \tag{6.5.3}
$$
$$
6{a_i}{x_i} + 2{b_i} = 6{a_{i + 1}}{x_{i + 1}} + 2{b_{i + 1}}   \tag{6.5.4}
$$
通过解方程的形式可以解出每一只三次式。而简而言之，也就是说某个数据点前后两条三次函数不仅在当前的函数值相等，一次导数值和二次导数值也要保持相等。
```python
# 进行三次样条拟合
ipo3 = spi.splrep(X, Y, k=3)  # 样本点导入，生成参数
iy3 = spi.splev(new_x, ipo3)  # 根据观测点和样条参数，生成插值
```

### 6.5.3 拉格朗日插值

对于一组数据{y}和下标{x}，定义n个拉格朗日插值基函数：
$$
{l_k}(x) = \prod\limits_{i = 0,i \ne k}^n {\frac{{x - {x_i}}}{{{x_k} - {x_i}}}}     \tag{6.5.5}
$$
这本质上是一个分式，当x=xk时lk(x)=1，这一操作实现了离散数据的连续化。按照对应下标的函数值加权求和可以得到整体的拉格朗日插值函数：
$$
L(x) = \sum\limits_{k = 0}^n {{y_k}{l_k}(x)}    \tag{6.5.6}
$$
但很不幸，Python没有为我们提供拉格朗日插值函数的方法。不过好在实现并不算太困难，我们可以自己写一个：
```python
def lagrange(x0,y0,x):
    y=[]
    for k in range(len(x)):
        s=0
        for i in range(len(y0)):
           t=y0[i]
           for j in range(len(y0)):
              if i!=j:
                t*=(x[k]-x0[j])/(x0[i]-x0[j])
           s+=t
        y.append(s)
    return y
```
通过一个简单的样例进行测试：
```python
from scipy.interpolate import interp1d
x0=[1,2,3,4,5]
y0=[1.6,1.8,3.2,5.9,6.8]
x=np.arange(1,5,1/30)
f1=interp1d(x0,y0,'linear')
y1=f1(x)
f2=interp1d(x0,y0,'cubic')
y2=f2(x)
y3=lagrange(x0,y0,x)
plt.plot(x0,y0,'r*')
plt.plot(x,y1,'b-',x,y2,'y-',x,y3,'r-')
plt.show()
```

