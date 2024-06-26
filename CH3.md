## 3.1 从线性代数到线性规划
### 3.1.1 中学阶段线性规划的局限性
从一个例子回复下中学线性规划的记忆：
若$x$, $y$满足条件$\displaystyle \left\{\begin{align} &x + y \geqslant 4\\ &x - y \leqslant 2 \\ &y \leqslant 3 \end{align}\right.$  则$z = 3x + y$ 的最小值为（）
A. 18			B. 10			C. 6				D. 4

方法一：将不等式组中的不等式两两配对成三个二元一次方程组求解，得到三个点，最后把三个点分别代入$z=3x+y$最后得到最小值
方法二：采取画图的策略，平移直线来求解。

中学的规划存在这样一些局限性：

- 决策变量（如果不好理解暂且称之为自变量吧）往往不止两三个；
- 当变量个数超过三个的时候还能在直角坐标系里面画图吗？不能了；
- 约束条件往往不止三个不等式，不等式可能比变量更多一些；
- 当变量较多的时候，还可能出现方程形式下的约束；
- 中学阶段我们只讨论了线性规划，但如果不等式或者目标函数非线性呢。

### 3.1.2 线性规划的基本形式

中学线性规划的局限性在于难以描述多约束、多变量，但无论是目标函数还是方程还是不等式，我们都可以看成是一个系数向量与变量向量在做乘法（例如，$2a+3b-c$实际上可以看成向量$[2,3,-1]$与向量$[a,b,c]$做内积）。多个约束无非就是把多个向量拼接在一块做成了一个矩阵而已。

我们把所有的方程约束中系数做成系数矩阵$A_{\text{eq}}$，等号右边的常数作为列向量$b_\text{eq}$；不等式约束中的系数矩阵$A$和不等号右边的常数$b$，为了方便起见通常将不等式统一为小于等于；变量$x$在向量$l_b$到$u_b$之间取值；目标函数的系数向量为$c$，那么线性规划的标准形式就如下所示：
$$
\begin{align}
\text{minimize}~&f = c^{\top}x\\[0.5em]
\text{subject to}~& Ax \leqslant b\\
& A_{\text{eq}}\,x = b_{\text{eq}}\\
&l_{b} \leqslant x \leqslant u_{b}
\end{align} \tag{3.1.1}
$$
> 这里的$\leqslant$是指两边向量的对应分量的小于等于关系，即对任意$i$满足$(Ax)_{i} \leqslant b_{i}$。第二行的 subject to 也常简写为 **s.t.**

为了方便matlab编程，我们通常将问题统一为函数极小值问题，不等约束统一为小于等于。如果原问题是最大值或者有大于等于，那就乘$-1$进行取反即可。可能我说这么半天读者并不一定能理解，这里我举一个例子，在matlab中整理一个线性规划的标准形式：

例子：将该线性规划整理为标准形式并将各矩阵存储在matlab变量区中：
$$
\begin{align}
\text{minimize}~&f = 3x_{1} + 2x_{2} - x_{3}\\[0.5em]
\text{s.t.}~
& 3x_{1} - x_{2} + x_{3} \leqslant 18\\
& x_{1} + 2x_{2} \leqslant 16\\
&x_{1} + x_{2} + x_{3} \geqslant 2\\
&x_{1} + 2x_{2} + 3x_{3} = 15\\
&x_{1} - x_{3} = 4\\
& 0 \leqslant x_{i} \leqslant 16, ~i=1,2,3.
\end{align} \tag{3.1.2}
$$
我们注意到有一个不等式里面是大于等于，所以左右两边乘-1；一个不等式一个方程里面缺少了一项，这是因为缺少的那一项系数是$0$。把各个矩阵和向量存在matlab里面。

## 3.2 使用Numpy进行矩阵运算

### 3.2.1 线性代数基本知识回顾

向量的维数可以是很多维，从代数的意义上你可以认为向量是一个集合，从几何的意义上你又可以认为向量是一个$n$维 Euclid 空间中的一个点：
$$
\boldsymbol{x} = [x_{1}, x_{2}, \dots, x_{n}]^{\top} \tag{3.2.1}
$$
> 注意：向量常用粗体（$\boldsymbol{a}$）或带箭头标识的字母（$\vec{a}$）表示。在本教程中统一用前者；在不引起歧义的情形下，不对向量和矩阵的符号加粗。

矩阵：
$$
A = \left[ \begin{matrix}
a_{1,1} & \cdots & a_{1,n}\\
\vdots & \ddots & \vdots\\
a_{m,1} & \cdots & a_{m,n}
\end{matrix} \right]_{m \times n} \tag{3.2.2}
$$
> 注意：
> 1. 本教程中的矩阵统一使用方括号；
> 2. 右下角的 $m \times n$ 表示矩阵的**形状**，在上文的例子中，若所有分量均为实数，则 $A \in \mathbb{R}^{m \times n}$；
> 3. 矩阵下标常用 $a_{ij}$ 表示。为避免歧义，本教程统一记为 $a_{i,j}$。

矩阵的乘法，它把两个矩阵分别按行、列规约：
$$
A_{m \times n} B_{n \times k} = \left[ \begin{matrix}
\boldsymbol a_{1}^{\top}\\
\boldsymbol a_{2}^{\top}\\
\vdots\\
\boldsymbol{a}_{m}^{\top}
\end{matrix} \right] 
[\boldsymbol{b}_{1}, \dots, \boldsymbol{b}_{k}] = 
\left[ \begin{matrix}
\boldsymbol{a}_{1}^{\top}\boldsymbol{b}_{1} & \cdots & \boldsymbol{a}_{1}^{\top}\boldsymbol{b}_{k}\\
\vdots & \ddots & \vdots \\
\boldsymbol{a}_{m}^{\top}\boldsymbol{b}_{1} & \cdots & \boldsymbol{a}_{m}^{\top}\boldsymbol{b}_{k}
\end{matrix} \right]_{m \times k},\tag{3.2.3}
$$
其中对所有的$i$和$j$，都有$\boldsymbol a_{i}, \boldsymbol{b}_{j} \in \mathbb{R}_{n}$。矩阵排列好以后除了按行可以规约为一群向量的纵向分布，也可以按列规约成一群向量的横向分布。于是才有了（2.10）中矩阵乘法的这个计算方法。每一项都是两个同为$n$维的向量数乘。
> 注意：矩阵乘法的维度要求第一个矩阵的列数和第二个矩阵的行数相等，因此要注意维度问题。另外**矩阵的乘法没有交换律**，在$AB$和$BA$都存在时，一般有$\color{red} AB \ne BA$ 。

行列式是一个数，它的值是可以算出来的！有关行列式的计算方法有很多，但最经典最通用的方法是代数余子式展开法。代数余子式的本质就是递归式求解，将行列式A中下标为（i,j）的元素所在行和所在列全部去除以后求新的行列式，再乘上对应的符号。而对于行列式A，计算定义为：

> 注意：行列式除了按某一行展开也可以按某一列展开，这一展开行或展开列的选取是任意的，方便计算即可。另外，矩阵可以不要求行列数相等但行列式必须行列数相等！

而递归到最后，我们逃不开最低的二阶行列式求解。二阶行列式的定义为：

将$n$阶行列式降低到$n-1$阶，$n-1$阶再降低为n-2阶，逐层展开到最后二阶，整个行列式求解就可以完成了。不过高阶行列式如果不是特殊行列式计算会有些复杂，我们可以将这个过程交给计算机程序来完成。

这样我们就可以在命令行输出矩阵A对应的行列式的值。有了行列式的概念，我们可以用它定义矩阵的逆矩阵计算方法。一个行列数均为n的矩阵的逆矩阵满足这样的定义：
方阵$A$的逆$A^{-1}$若存在，则满足下面的等式：
$$
A^{-1}A = AA^{-1} = I = \left[ \begin{matrix}
1 \\
&1\\
&&\ddots&\\
&&&1
\end{matrix} \right] = \text{diag}(1, \dots, 1).\tag{3.2.4}
$$




附上自己整理的部分线性代数基本（后续待补充完善）
向量是一个有序的数字列表，可以表示为一个列或行。在n维空间中，一个向量有n个分量。

数学表示：

- 列向量：$\vec{a} = \begin{pmatrix} a_1 \ a_2 \ \vdots \ a_n \end{pmatrix}$
- 行向量：$\vec{a} = (a_1, a_2, \ldots, a_n)$

向量可以看作是从原点到空间中某点的有向线段。

2. 矩阵的定义：

矩阵是一个矩形数组，由m行n列的数字组成。一个m×n矩阵有m行和n列。

数学表示：  
$$A = \begin{pmatrix}  
a_{11} & a_{12} & \cdots & a_{1n} \\  
a_{21} & a_{22} & \cdots & a_{2n} \\  
\vdots & \vdots & \ddots & \vdots \\ 
a_{m1} & a_{m2} & \cdots & a_{mn}  
\end{pmatrix}$$


其中，$a_{ij}$ 表示第$i$行第$j$列的元素。

3. 向量和矩阵的关系：

- 列向量可以看作是m×1的矩阵。
- 行向量可以看作是1×n的矩阵。
- n×1的矩阵通常被称为列向量，1×m的矩阵通常被称为行向量。

4. 线性代数中的重要概念：

- 向量空间：由所有可能的向量组成的集合，满足加法和标量乘法运算。
- 线性变换：可以用矩阵来表示的向量空间之间的函数。
- 矩阵乘法：可以看作是线性变换的复合。

5. 向量和矩阵的运算：

- 向量加法：对应分量相加。
- 向量的标量乘法：每个分量乘以标量。
- 矩阵加法：对应元素相加。
- 矩阵乘法：行与列的点积。

### 3.2.2 numpy基本使用

numpy的几种属性:
* `ndim`：维度
* `shape`：行数和列数
* `size`：元素个数
####  Numpy 的创建`array`
* `array`：创建数组
* `dtype`：指定数据类型
* `zeros`：创建数据全为`0`
* `ones`：创建数据全为`1`
* `empty`：创建数据接近`0`
* `arrange`：按指定范围创建数据
* `linspace`：创建线段

```python 
import numpy as np

#1. 创建数组
a = np.array([2,23,4])
print(f"1. 基本数组:",a)
print('dim（维度）:',a.ndim) # 维度
print('shape（行列数）:',a.shape) # 行数和列数
print('size（元素个数）:',a.size) # 元素个数
print("dtype(数据类型):", a.dtype) # 数据类型
print('-------------------------')

# 2. 指定数据类型
b = np.array([2,23,4], dtype=np.float32)
print(f"2. 指定数据类型:",b)
print('dim（维度）:',b.ndim) # 维度
print('shape（行列数）:',b.shape) # 行数和列数
print('size（元素个数）:',b.size) # 元素个数
print("dtype(数据类型):", b.dtype) # 数据类型
print('-------------------------')

# 3. 创建全零数组
c = np.zeros((2, 3))
print(f"3. 全零数组:",c)
print('dim（维度）:',c.ndim) # 维度
print('shape（行列数）:',c.shape) # 行数和列数
print('size（元素个数）:',c.size) # 元素个数
print("dtype(数据类型):", c.dtype) # 数据类型
print('-------------------------')

# 4. 创建全一数组
d = np.ones((2, 2))
print(f"4. 全一数组:",d)
print('dim（维度）:',d.ndim) # 维度
print('shape（行列数）:',d.shape) # 行数和列数
print('size（元素个数）:',d.size) # 元素个数
print("dtype(数据类型):", d.dtype) # 数据类型
print('-------------------------')

# 5. 创建接近零的数组
e = np.empty((2, 2))
print(f"5. 接近零的数组:",e)
print('dim（维度）:',e.ndim) # 维度
print('shape（行列数）:',e.shape) # 行数和列数
print('size（元素个数）:',e.size) # 元素个数
print("dtype(数据类型):", e.dtype) # 数据类型
print('-------------------------')

# 6. 使用 arange 创建数组
f = np.arange(0, 10, 2)
print(f"6. arange 创建的数组:",f)
print('dim（维度）:',f.ndim) # 维度
print('shape（行列数）:',f.shape) # 行数和列数
print('size（元素个数）:',f.size) # 元素个数
print("dtype(数据类型):", f.dtype) # 数据类型
print('-------------------------')

# 7. 使用 linspace 创建数组
g = np.linspace(0, 1, 5)
print(f"7. linspace 创建的数组:",g)
print('dim（维度）:',g.ndim) # 维度
print('shape（行列数）:',g.shape) # 行数和列数
print('size（元素个数）:',g.size) # 元素个数
print("dtype(数据类型):", g.dtype) # 数据类型
print('-------------------------')

# 8. 创建二维数组
h = np.array([[1, 2, 3], [4, 5, 6]])
print(f"8. 二维数组:",h)
print('dim（维度）:',h.ndim) # 维度
print('shape（行列数）:',h.shape) # 行数和列数
print('size（元素个数）:',h.size) # 元素个数
print("dtype(数据类型):", h.dtype) # 数据类型
print('-------------------------')
```

#### numpy的几种基本运算

```python
import numpy as np

a = np.array([10, 20, 30, 40])
b = np.arange(4)  # [0, 1, 2, 3]
c = np.array([[1, 2], [3, 4]])

print("数组 a:", a)
print("数组 b:", b)
print('-------------------------')

# 1. 基本算术运算
print("1. 基本算术运算")
print("a + b =", a + b)  # 逐元素加法
print("a - b =", a - b)  # 逐元素减法
print("a * b =", a * b)  # 逐元素乘法
print("a / b =", a / b)  # 逐元素除法（注意：可能出现除以零的警告）
print("a ** 2 =", a ** 2)  # 逐元素平方
print("a % 3 =", a % 3)  # 逐元素取模
print('-------------------------')

# 2. 比较运算
print("2. 比较运算")
print("a > 25 =", a > 25)
print("a == b =", a == b)
print('-------------------------')

# 3. 数学函数
print("3. 数学函数")
print("sin(a) =", np.sin(a))
print("exp(b) =", np.exp(b))
print("sqrt(a) =", np.sqrt(a))
print('-------------------------')

# 4. 统计函数
print("4. 统计函数")
print("a 的平均值:", np.mean(a))
print("b 的和:", np.sum(b))
print("a 的最大值:", np.max(a))
print("b 的最小值:", np.min(b))
print("a 的最小值索引:", a.argmin())
print("a 的最大值索引:", a.argmax())
print("a 的加权平均值 (权重为 [1,2,3,4]):", np.average(a, weights=[1,2,3,4]))
print('-------------------------')

# 5. 线性代数运算
print("5. 线性代数运算")
print("a 和 b 的点积:", np.dot(a, b))
print("a 和 b 的点积:", a.dot(b))
print("a 的转置:", a.T)  # 对于1D数组，转置没有效果
print('-------------------------')

# 6. 数组操作
print("6. 数组操作")
print("连接 a 和 b:", np.concatenate((a, b)))
print("重复 b 两次:", np.tile(b, 2))
print("a 的累积和:", np.cumsum(a))
print("a 的差分:", np.diff(a))
print("将 a 重塑为 2x2 数组:\n", a.reshape(2, 2))
print("c 的转置:\n", c.transpose())
print('-------------------------')

# 7. 排序和唯一值
print("7. 排序和唯一值")
d = np.array([3, 1, 4, 1, 5, 9, 2, 6])
print("原数组 d:", d)
print("排序后的 d:", np.sort(d))
print("d 的唯一值:", np.unique(d))
print('-------------------------')

# 8. 条件操作
print("8. 条件操作")
print("将 a 中大于 25 的元素替换为 100:")
print(np.where(a > 25, 100, a))
print('-------------------------')

# 9. 线性代数
print("9. 线性代数")
print("a 和 b 的点积:", np.dot(a, b))
print("c 的行列式:", np.linalg.det(c))
print("c 的逆矩阵:\n", np.linalg.inv(c))
print('-------------------------')

# 10. 随机数生成
print("10. 随机数生成")
print("生成 3 个随机数:", np.random.rand(3))
print("从正态分布生成 4 个随机数:", np.random.randn(4))
print("从 1 到 10 中随机选择 5 个整数:", np.random.randint(1, 11, 5))
```

#### Numpy `array` 合并

```python
import numpy as np

A = np.array([1, 1, 1])
B = np.array([2, 2, 2])

print("数组 A:", A)
print("数组 B:", B)
print('-------------------------')

# 1. 使用 np.concatenate()
print("1. 使用 np.concatenate()")
C1 = np.concatenate((A, B))
print("水平合并 A 和 B:", C1)

# 将 A 和 B 转换为二维数组以进行垂直合并
A_2d = A.reshape(1, -1)
B_2d = B.reshape(1, -1)
C2 = np.concatenate((A_2d, B_2d), axis=0)
print("垂直合并 A 和 B:\n", C2)
print('-------------------------')

# 2. 使用 np.vstack() 和 np.hstack()
print("2. 使用 np.vstack() 和 np.hstack()")
C3 = np.hstack((A, B))
print("水平合并 A 和 B (使用 hstack):", C3)

C4 = np.vstack((A, B))
print("垂直合并 A 和 B (使用 vstack):\n", C4)
print('-------------------------')

# 3. 使用 np.column_stack() 和 np.row_stack()
print("3. 使用 np.column_stack() 和 np.row_stack()")
C5 = np.column_stack((A, B))
print("作为列合并 A 和 B:\n", C5)

C6 = np.row_stack((A, B))
print("作为行合并 A 和 B:\n", C6)
print('-------------------------')

# 4. 使用 np.stack()
print("4. 使用 np.stack()")
C7 = np.stack((A, B))
print("沿新轴合并 A 和 B:\n", C7)

C8 = np.stack((A, B), axis=1)
print("沿第二个轴合并 A 和 B:\n", C8)
print('-------------------------')

# 5. 使用 np.dstack() 
print("5. 使用 np.dstack()")
C9 = np.dstack((A, B))
print("深度合并 A 和 B:\n", C9)
print("C9 的形状:", C9.shape)
```

####  Numpy `array`的分割

```python

import numpy as np

A = np.arange(12).reshape((3, 4))

print("原始数组 A:")
print(A)
print('-------------------------')

# 1. 使用 np.split()
print("1. 使用 np.split()")
# 水平分割成 2 个数组
B1 = np.split(A, 2, axis=1)
print("水平分割成 2 个数组:")
print(B1)

# 垂直分割成 3 个数组
B2 = np.split(A, 3, axis=0)
print("垂直分割成 3 个数组:")
print(B2)
print('-------------------------')

# 2. 使用 np.hsplit()
print("2. 使用 np.hsplit()")
# 水平分割成 2 个数组
B3 = np.hsplit(A, 2)
print("水平分割成 2 个数组:")
print(B3)
print('-------------------------')

# 3. 使用 np.vsplit()
print("3. 使用 np.vsplit()")
# 垂直分割成 3 个数组
B4 = np.vsplit(A, 3)
print("垂直分割成 3 个数组:")
print(B4)
print('-------------------------')

# 4. 使用 np.array_split() 进行不等分割
print("4. 使用 np.array_split() 进行不等分割")
# 水平不等分割成 3 个数组
B5 = np.array_split(A, 3, axis=1)
print("水平不等分割成 3 个数组:")
print(B5)
print('-------------------------')

# 5. 使用切片
print("5. 使用切片")
B6 = A[:, :2]  # 前两列
B7 = A[:, 2:]  # 后两列
print("前两列:")
print(B6)
print("后两列:")
print(B7)
print('-------------------------')

# 6. 使用 np.split() 和指定的分割点
print("6. 使用 np.split() 和指定的分割点")
B8 = np.split(A, [1, 3], axis=1)
print("在列索引 1 和 3 处分割:")
print(B8)

```

## 3.3 线性规划的算法原理

### 3.3.1 单纯形法

经典的凸优化教材会把模型写成另外一种形式：
$$
\begin{align}
\text{maximize}~& f = c^{\top}X\\[0.5em]
\text{s.t.}~
&A^{*}\tilde{X} = b^{*}\\
& X \geqslant 0.
\end{align}\tag{3.3.1}
$$
为了和2.1当中提出的标准形式区分，我们暂且把这种形式称作**规范形式**

松弛变量
例如，对于不等式$2a+3b+c<10$，左边比右边小，如将不等式转换成等式，可以将不等式左右的差额记作d，不等式就可以变成等式$2a+3b+c+d=10$。这里的d被称为**松弛变量**。包括决策变量的上下界$l_b$和$u_b$也会被转化为不等关系引入松弛量

在单纯形法中，我们解决问题通常从理论上都会把问题转换为规范形式来求解，对每一个不等式都引入一个松弛变量去增广我们的原问题。但这些松弛变量不会出现在目标函数当中。

> 注意：在程序设计中我们输入的是它的标准形式，而在matlab底层以规范形式进行运算，只是从标准形式到规范形式这个操作我们看不见。不等式条件中增广了n个松弛变量的同时等式条件也会增广，只不过在增广后的等式条件中松弛变量的系数都是0。

单纯形法的步骤包括如下几个步骤：

1. 确定初始可行基和初始基可行解，并建立初始单纯形表。
2. 在当前表的目标函数对应的行中，若所有非基变量的系数非正，则得到最优解，算法终止；否则进入下一步。
3. 若单纯形表中$1 \cdots m$列构成单位矩阵，在$j=m+1\cdots n$列中，若有某个对应$x_k$的系数列向量$P_k \leqslant 0$，则停止计算。否则，转入下一步。
4. 挑选目标函数对应行中系数最大的非基变量作为进基变量。假设$x_{k}$为进基变量，按如下规则计算，可确定$x_{u}$为出基变量，转下一步:$$\theta = \min \left.\left\{ \frac{b_{i}}{a_{i,k}} \right| a_{i,k} > 0 \right\} = \frac{b_{u}}{a_{u,k}}, \tag{3.3.2}$$    其中$b_{i}$是规范型规划的常数项，$a_{i,k}$即为在第$i$个约束中变量$k$的系数。
5. 以$a_{u,k}$为主元素进行迭代，对$x_k$所对应的列向量进行如下变换：$$P_{k} = [a_{1,k}, a_{2,k}, \dots, a_{u,k}, \dots, a_{m,k}]^{\top} = [0, 0, \dots, 1, \dots, 0]^{\top}\tag{3.3.3}$$    也即令向量$P_{k}$除了第$u$个元素为$1$外其他元素都为零。
6. 重复2-5步，直到所有检验数非正后终止，得到最优解。

**例3.3** 利用单纯形法解下面这个简单的规划案例：
$$
\begin{align}
\text{minimize}~&f = -5x_{1} - x_{2}\\[0.5em]
\text{s.t.}~
& x_{1} + x_{2} \leqslant 5\\
& 2x_{1} + 0.5x_{2} \leqslant 8\\
& x_{1},x_{2} \geqslant {0.}
\end{align} \tag{3.3.4}
$$

首先我们利用松弛变量将这个问题变成规范型：
$$
\begin{align}
\text{minimize}~&f = -5x_{1} - x_{2}\\[0.5em]
\text{s.t.}~
& x_{1} + x_{2} + x_{3} = 5\\
& 2x_{1} + 0.5x_{2} + x_{4} = 8\\
& x_{1},x_{2}, x_{3}, x_{4} \geqslant {0.}
\end{align} \tag{3.3.5}
$$

针对这个问题，列出如图所示的规划表

教材很棒，配合B站视频服用，更加直观（B站视频是求max，非min），看完后，配合草稿纸，已经独立完成演算。

参考B站视频
[基本单纯形法解线性规划问题示例_哔哩哔哩_bilibili](https://www.bilibili.com/video/BV11f4y1x7sK/?spm_id_from=333.788.recommend_more_video.0&vd_source=9891c407e4c3353dc637cfd6405c2e5b)

```python
import numpy as np

# 定义枢轴操作函数
def pivot(d, bn):
    l = list(d[0][:-2])  # 获取目标函数行的系数
    jnum = l.index(max(l))  # 找到最大系数对应的变量编号（进基变量）
    m = []
    for i in range(bn):
        if d[i][jnum] == 0:
            m.append(0.)
        else:
            m.append(d[i][-1] / d[i][jnum])  # 计算比值
    inum = m.index(min([x for x in m[1:] if x != 0]))  # 找到最小非零比值对应的行号（出基变量）
    s[inum - 1] = jnum  # 更新基变量列表
    r = d[inum][jnum]
    d[inum] /= r  # 枢轴行标准化
    for i in [x for x in range(bn) if x != inum]:
        r = d[i][jnum]
        d[i] -= r * d[inum]  # 更新其他行

# 定义求解函数
def solve(d, bn):
    flag = True
    while flag:
        if max(list(d[0][:-1])) <= 0:  # 检查是否所有系数都小于等于0
            flag = False
        else:
            pivot(d, bn)

# 定义打印解的函数
def printSol(d, cn):
    for i in range(cn - 1):
        if i in s:
            print("x" + str(i) + "=%.2f" % d[s.index(i) + 1][-1])
        else:
            print("x" + str(i) + "=0.00")
    print("objective is %.2f" % (d[0][-1]))

# 初始化数据
d = np.array([[5, 1, 0, 0, 0], [1, 1, 1, 0, 5], [2, 1/2, 0, 1, 8]])
(bn, cn) = d.shape
s = list(range(cn - bn, cn - 1))  # 初始基变量列表

# 求解并打印结果
solve(d, bn)
printSol(d, cn)
#x0=4.00
#x1=0.00
#x2=1.00
#x3=0.00
#objective is -20.00
```


### 3.3.2 内点法

单纯形法之所以需要遍历所有顶点才能获得最优解，归根结底还是在于单纯形算法的搜索过程是从一个顶点出发，然后到下一个顶点，就这样一个顶点一个顶点的去搜寻最优解。单纯形算法的搜索路径始终是沿着多面体的边界的。显然，当初始点离最优点的距离很远的时候单纯形算法的搜索效率就会大大降低。 能否直接从多边形内部打进来呢？这就需要用到内点法

内点法的算法原理：
* 令 $k=0$，获得初始可行解$x_0$，满足如下条件: $Ax_0>b$,$x_0>b$
* 计算损失：$$r_{k} = c - A^{\top}w_{k}, \quad w_{k} = (AX_{k}^{2}A)^{-1}AX_{k}^{2}c \tag{3.3.6}$$
* 检查是否为最优解，若满足，则输出最优解；若不满足，执行下一步
* 计算搜索方向：$$d_{y, k} = -\Big[ I - X_{k}A^{\top}(AX_{k}^{2}A)^{-1}AX_{k} \Big]X_{k}c = -X_{k}r_{k} \tag{3.3.7}$$
* 若梯度大于$0$，表明该问题无解；若存在$0$项，则存在最优解
* 计算步长$$a_{k} = \min \left.\left\{ \frac{a}{-(\boldsymbol{d}_{y, k})_{i}} \right| (\boldsymbol{d}_{y,k})_{i} < 0 \right\}, \quad 0 \leqslant a \leqslant 1 \tag{3.3.8}$$
* 更新当前解$$x_{k+1} = x_{k} + a_{k}X_{k}d_{y,k} \tag{3.3.9}$$

```python

import numpy as np

def Interior_Point(c, A, b):
    # 检查输入矩阵的形状是否匹配
    if c.shape[0] != A.shape[1]:
        print("A和C形状不匹配")
        return 0
    if b.shape[0] != A.shape[0]:
        print("A和b形状不匹配")
        return 0

    # 初始化解向量和参数
    x = np.ones((A.shape[1], 1))  # 决策变量初始化为1
    v = np.ones((b.shape[0], 1))  # 对偶变量初始化为1
    lam = np.ones((x.shape[0], 1))  # 拉格朗日乘子初始化为1
    mu = 1  # 障碍参数初始化为1
    n = A.shape[1]

    # 初始化对角矩阵
    x_ = np.diag(x.flatten())
    lam_ = np.diag(lam.flatten())

    # 初始化残差向量
    r1 = np.dot(A, x) - b
    r2 = np.dot(np.dot(x_, lam_), np.ones((x.shape[0], 1))) - mu * np.ones((x.shape[0], 1))
    r3 = np.dot(A.T, v) + c - lam
    r = np.vstack((r1, r2, r3))

    # 初始化雅可比矩阵的零矩阵和单位矩阵
    zero11 = np.zeros((A.shape[0], x.shape[0]))
    zero12 = np.zeros((A.shape[0], A.shape[0]))
    zero22 = np.zeros((x.shape[0], A.shape[0]))
    zero33 = np.zeros((A.shape[1], A.shape[1]))
    one31 = np.eye(A.shape[1])

    # 设置容忍度
    tol = 1e-8
    t = 1
    alpha = 0.5

    # 迭代求解
    while np.max(np.linalg.norm(r, axis=0)) > tol:
        print("-----------------step", t, "-----------------")

        # 计算雅可比矩阵
        nablaF = np.vstack((np.hstack((zero11, zero12, A)),
                            np.hstack((x_, zero22, lam_)),
                            np.hstack((-one31, A.T, zero33))))

        # 解线性方程组得到delta
        delta = np.linalg.solve(nablaF, -r)
        delta_lam = delta[:lam.shape[0], :]
        delta_v = delta[lam.shape[0]:lam.shape[0] + v.shape[0], :]
        delta_x = delta[lam.shape[0] + v.shape[0]:, :]

        # 更新alpha
        alpha = Alpha(c, A, b, lam, v, x, alpha, delta_lam, delta_v, delta_x)

        # 更新解向量和参数
        lam += alpha * delta_lam
        v += alpha * delta_v
        x += alpha * delta_x
        x_ = np.diag(x.flatten())
        lam_ = np.diag(lam.flatten())
        mu = (0.1 / n) * np.dot(lam.flatten(), x.flatten())

        # 计算更新后的残差
        r1 = np.dot(A, x) - b
        r2 = np.dot(np.dot(x_, lam_), np.ones((x.shape[0], 1))) - mu * np.ones((x.shape[0], 1))
        r3 = np.dot(A.T, v) + c - lam
        r = np.vstack((r1, r2, r3))

        # 输出当前步的信息
        print("x的取值", x.flatten())
        print("v的取值", v.flatten())
        print("lam的取值", lam.flatten())
        print("mu的取值", mu)
        print("alpha的取值", alpha)
        z = (c.T @ x).flatten()[0]
        print("值为", z)

        t += 1

    print("##########################找到最优点##########################")
    print("x的取值", x.flatten())
    print('最优值为', z)

# 计算步长alpha
def Alpha(c, A, b, lam, v, x, alpha, delta_lam, delta_v, delta_x):
    alpha_x = []
    alpha_lam = []
    for i in range(x.shape[0]):
        if delta_x.flatten()[i] < 0:
            alpha_x.append(x.flatten()[i] / -delta_x.flatten()[i])
        if delta_lam.flatten()[i] < 0:
            alpha_lam.append(lam.flatten()[i] / -delta_lam.flatten()[i])
    if not alpha_x and not alpha_lam:
        return alpha
    else:
        alpha_x.append(np.inf)
        alpha_lam.append(np.inf)
        alpha_x = np.array(alpha_x)
        alpha_lam = np.array(alpha_lam)
        alpha_max = min(np.min(alpha_x), np.min(alpha_lam))
        alpha_k = min(1, 0.99 * alpha_max)
    return alpha_k

# 示例调用
c = np.array([-5, -1, 0, 0]).reshape(-1, 1)
A = np.array([[1, 1, 1, 0], [2, 0.5, 0, 1]])
b = np.array([5, 8]).reshape(-1, 1)
Interior_Point(c, A, b)
#x的取值 [3.99999999 0.00000002 0.99999999 0.        ]
#最优值为 -19.999999990938825
```


## 3.4 线性规划的建模案例

### 3.4.1  加工厂的加工计划

**例3.4** 一家加工厂使用牛奶生产A,B两种奶制品，1桶牛奶经甲机器加工12小时得到3kgA,也可以经过乙机器8小时得到4kgB,根据市场需求，生产的A、B可以全部出售并且每kgA获利24元、每kgB获利16元。现在该工厂每天获得50桶牛奶供应，所有工人的最大劳动时间之和为480小时，甲机器每天最多加工100kgA,乙机器加工不限量，请你为该工厂设计生产计划，使得每天的利润最大。

假设每天用于生产A产品的牛奶为$x_{1}$桶，用于生产B产品的牛奶为$x_{2}$桶，每天的利润为$z$元。问题中要优化的目标是利润，一桶牛奶给甲机器能得到3kgA，1kgA能获利24元，也就是一桶牛奶给甲能获得72元利润。同理，一桶牛奶给乙也就能获得$4\times 16=64$元利润。约束条件包括：牛奶总数只有50桶，工人劳动时间之和不能超过480小时，甲机器的加工容量上限，自变量非负。决策变量为甲乙各自使用的牛奶桶数。
根据题意建立数学模型：
$$
\begin{align}
\text{minimize }~& z = -3 \times 24x_{1} - 4 \times 16x_{2} \\[0.5em]
\text{s.t.}~
& x_{1} + x_{2} \leqslant 50\\
& 12x_{1} + 8x_{2} \leqslant 480\\
& 3x_{1} \leqslant 100\\
& x_{1}, x_{2} \geqslant 0
\end{align} \tag{3.4.1}
$$

```python
from scipy.optimize import linprog
c=[-72,-64]
A=[[1,1],[12,8]]
b=[[50],[480]]
bounds=((0,100/3.0),(0,None))
res=linprog(c=c, A_ub=A, b_ub=b, A_eq=None, b_eq=None, bounds=bounds) 
res
```

```python
#输出res如下：
		#优化成功完成，并且找到了最优解。HiGHS 是 SciPy 使用的求解器之一
        message: Optimization terminated successfully. (HiGHS Status 7: Optimal) 
        #优化成功完成
        success: True
        #状态码，0 成功
         status: 0
         #目标函数最优解，负数因为求的是最大值
            fun: -3360.0
         #最优解，即 x1 = 20, x2 = 30
              x: [ 2.000e+01  3.000e+01]
         #进行了 2 次迭代
            nit: 2
         #变量与其下界的差距
          lower:  residual: [ 2.000e+01  3.000e+01]
         #如果稍微改变边界会对目标函数产生的影响
                 marginals: [ 0.000e+00  0.000e+00]
         #变量与其上界的差距
          upper:  residual: [ 1.333e+01        inf]
          #如果稍微改变边界会对目标函数产生的影响
                 marginals: [ 0.000e+00  0.000e+00]
         #没有等式约束
          eqlin:  residual: []
                 marginals: []
        # 不等式约束的松弛值，这里两个约束都是紧的
        ineqlin:  residual: [ 0.000e+00  0.000e+00]
        # 略微放宽约束会如何影响目标函数
                 marginals: [-4.800e+01 -2.000e+00]
 #  0 线性规划问题
 mip_node_count: 0
 # 用于混合整数规划，这里无关
 mip_dual_bound: 0.0
 # 混合整数规划中最优解和最佳边界之间的差距，这里无关
        mip_gap: 0.0

```


### 3.4.2  油料的采购与加工计划

**例3.5** 某加工厂加工一种油，原料为五种油(植物油1,植物油2、非植物油1,非植物油2、非植物油3),每种油的价格、硬度如图表所示，最终生产的成品将以150英镑/吨卖出

|      | 植物油1 | 植物油2 | 非植物油1 | 非植物油2 | 非植物油3 |
| :--- | :--- | :--- | :---- | :---- | :---- |
| 进货价格 | 110  | 120  | 130   | 110   | 115   |
| 硬度值  | 8.8  | 6.1  | 2.0   | 4.2   | 5.0   |

每个月能够提炼的植物油不超过200吨、非植物油不超过250吨，假设提炼过程中油料没有损失，提炼费用忽略不计，并且最终的产品的硬度需要在(3-6)之间(假设硬度的混合时线性的)。根据以上信息，请你为加工厂指定月采购和加工计划。


假设$x_1$,$x_2$,$x_3$,$x_4$,$x_5$分别为每月需要采购的原料油吨数，$x_6$为每个月加工的成品油吨数，由于不考虑油料损失，存在关系：
$$
x_{6} = x_{1} + x_{2} + x_{3} + x_{4} + x_{5}, \tag{3.4.2}
$$
平均的硬度为：
$$
\eta = \frac{\sum\limits_{i=1}^{5} w_{i}x_{i}}{x_{6}}, \tag{3.4.3} 
$$
加上植物油重量限制和非植物油重量限制，根据题意，可以列出规划模型如下：
$$
\begin{align}
\text{minimize}~& z = 110x_{1} + 120x_{2} + 130x_{3} + 110x_{4} + 115x_{5} - 150x_{6} \\[0.5em]
\text{s.t.}~
& x_{1} + x_{2} \leqslant 200\\
& x_{3} + x_{4} + x_{5} \leqslant 250\\
& 8.8x_{1} + 6.1x_{2} + 2.0x_{3} + 4.2x_{4} + 5.0x_{5} \leqslant 6x_{6}\\
& 8.8x_{1} + 6.1x_{2} + 2.0x_{3} + 4.2x_{4} + 5.0x_{5} \geqslant 3x_{6}\\
& x_{1} + x_{2} + x_{3} + x_{4} + x_{5} = x_{6}\\
& x_{i} \geqslant 0, \quad i = 1, 2, \dots, 6
\end{align} \tag{3.4.4}
$$

```python
c=[110,120,130,110,115,-150]
A=[[1,1,0,0,0,0],[0,0,1,1,1,0],[8.8,6.1,2.0,4.2,5.0,-6],[-8.8,-6.1,-2.0,-4.2,-5.0,3]]
b=[[200],[250],[0],[0]]
aeq=[[1,1,1,1,1,-1]]
beq=[[0]]
bounds=((0, None),(0, None),(0, None),(0, None),(0,None),(0,450))

# bounds=((0, None),(0, None),(0, None),(0, None),(0,None),(0,None))

res=linprog(c=c, A_ub=A, b_ub=b, A_eq=aeq, b_eq=beq, bounds=bounds)
print(res)

#output
       message: Optimization terminated successfully. (HiGHS Status 7: Optimal)
        success: True
         status: 0
            fun: -17592.59259259259
              x: [ 1.593e+02  4.074e+01  0.000e+00  2.500e+02  0.000e+00
                   4.500e+02]
            nit: 4
          lower:  residual: [ 1.593e+02  4.074e+01  0.000e+00  2.500e+02
                              0.000e+00  4.500e+02]
                 marginals: [ 0.000e+00  0.000e+00  1.185e+01  0.000e+00
                              7.963e+00  0.000e+00]
          upper:  residual: [       inf        inf        inf        inf
                                    inf  0.000e+00]
                 marginals: [ 0.000e+00  0.000e+00  0.000e+00  0.000e+00
                              0.000e+00 -2.963e+01]
          eqlin:  residual: [ 0.000e+00]
                 marginals: [ 1.426e+02]
        ineqlin:  residual: [ 0.000e+00  0.000e+00  0.000e+00  1.350e+03]
                 marginals: [-0.000e+00 -1.704e+01 -3.704e+00 -0.000e+00]
 mip_node_count: 0
 mip_dual_bound: 0.0
        mip_gap: 0.0

```

### 3.4.3  农民承包土地问题


除了scipy以外，还有没有其他工具可以求解规划问题呢？可以再关注一个工具包*pulp*，这个工具包专门针对线性规划问题做出了很多补充。使用pulp求解规划问题主要是三个组成部分：

* `LpProblem(name='NoName', sense=LpMinimize)`用于定义问题与约束条件
* `solve(solver=None, **kwargs)`用于定义求解方法
* `LpVariable(name, lowBound=None, upBound=None, cat='Continuous', e=None)`用于定义决策变量

例如，如果我们要求解这样一个问题：
$$
\begin{align}
\text{maximize}~& z = 2x_{1} + 3x_{2} + x_{3} \\[0.5em]
\text{s.t.}~
& x_{1} + 2x_{2} + 4x_{3} = 101\\
& x_{1} + 4x_{2} + 2x_{3} \geqslant 8\\
& 3x_{1} + 2x_{2} \geqslant 6\\
& x_{i} \geqslant 0, \quad i=1,2,3
\end{align} \tag{3.4.5}
$$
```python
import pulp as pp

# 目标函数的系数

z = [2, 3, 1]
a = [[1, 4, 2], [3, 2, 0]]
b = [8,6]
aeq = [[1,2,4]]
beq = [101]

# 确定最大最小化问题，当前确定的是最大化问题

m = pp.LpProblem(sense=pp.LpMaximize)

# 定义三个变量放到列表中

x = [pp.LpVariable(f'x{i}', lowBound=0) for i in [1, 2, 3]]

# 定义目标函数，并将目标函数加入求解的问题中

m += pp.lpDot(z, x) # lpDot 用于计算点积

# 设置比较条件

for i in range(len(a)):
    m += (pp.lpDot(a[i], x) >= b[i])

# 设置相等条件

for i in range(len(aeq)):
    m += (pp.lpDot(aeq[i], x) == beq[i])

# 求解

m.solve()

# 输出结果

print(f'优化结果：{pp.value(m.objective)}')
print(f'参数取值：{[pp.value(var) for var in x]}')
#优化结果：202.0
#参数取值：[101.0, 0.0, 0.0]

```

**例3.6** 一个农民承包了6块耕地共300亩，准备播种小麦、玉米、水果和蔬菜四种农产品，各种农产品的计划播种面积、每块土地种植不同农产品的单产收益如下表：

<table>
  <thead>
    <tr>
	    <th ROWSPAN="2"></th>
      <th COLSPAN="6">单产收益（元/亩）</th>
      <th ROWSPAN="2">计划播种面积（亩）</th>
    </tr>
    <tr>
      <th>地块1</th>
      <th>地块2</th>
      <th>地块3</th>
      <th>地块4</th>
      <th>地块5</th>
      <th>地块6</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td>小麦</td>
      <td>500</td>
      <td>550</td>
      <td>630</td>
      <td>1100</td>
      <td>800</td>
      <td>700</td>
      <td>76</td>
    </tr>
    <tr>
      <td>玉米</td>
      <td>800</td>
      <td>700</td>
      <td>600</td>
      <td>950</td>
      <td>900</td>
      <td>930</td>
      <td>88</td>
    </tr>
    <tr>
      <td>水果</td>
      <td>1000</td>
      <td>960</td>
      <td>840</td>
      <td>650</td>
      <td>600</td>
      <td>700</td>
      <td>96</td>
    </tr>
    <tr>
      <td>蔬菜</td>
      <td>1200</td>
      <td>1040</td>
      <td>980</td>
      <td>860</td>
      <td>880</td>
      <td>780</td>
      <td>40</td>
    </tr>
    <tr>
      <td>地块面积（亩）</td>
      <td>42</td>
      <td>56</td>
      <td>44</td>
      <td>39</td>
      <td>60</td>
      <td>59</td>
      <td></td>
    </tr>
  </tbody>
</table>
问如何安排种植计划，可得到最大收益。


```python
import pulp
import numpy as np
def transportation_problem(costs, x_max, y_max):
    row = len(costs)
    col = len(costs[0])
    prob = pulp.LpProblem('Transportation Proble',sense=pulp.LpMaximize)
    #var = [[pulp.LpVariable(f'x{i}{j}',lowBound=0,cat=pulp.LpInteger) for j in range(col)] for i in range(row)]
    #pulp 不鞥使用空格命名变量，如这里使用f'x{i}{j}',执行后提示warning
    #warnings.warn("Spaces are not permitted in the name. Converted to '_'")
    var = [[pulp.LpVariable(f'x_{i}_{j}',lowBound=0,cat=pulp.LpInteger) for j in range(col)] for i in range(row)]

    # 转为一维

    flatten = lambda x:[y for l in x for y in flatten(l)] if type(x) is list else [x]
    prob += pulp.lpDot(flatten(var),costs.flatten())
    for i in range(row):
        prob += (pulp.lpSum(var[i]) <= x_max[i])
    for j in range(col):
        prob += (pulp.lpSum([var[i][j] for i in range(row)]) <= y_max[j])
    prob.solve()
    return {'objective':pulp.value(prob.objective),'var':[[pulp.value(var[i][j]) for j in range(col)] for i in range(row)]}
costs = np.array([[500,550,630,1000,800,700],
                [800,700,600,950,900,930],
                [1000,960,840,650,600,700],
                [1200,1040,980,860,880,780]])
max_plant = [76,88,96,40]
max_cultivation = [42,56,44,39,60,59]
res = transportation_problem(costs, max_plant, max_cultivation)
print(f'最大值为{res["objective"]}')
print("各个变量的取值为：")
print(res['var'])
# 最大值为284230.0
# 各变量的取值为：
# [[0.0, 0.0, 6.0, 39.0, 31.0, 0.0],
#  [0.0, 0.0, 0.0, 0.0, 29.0, 59.0],
#  [2.0, 56.0, 38.0, 0.0, 0.0, 0.0],
#  [40.0, 0.0, 0.0, 0.0, 0.0, 0.0]]
```



## 3.5  从线性规划到非线性规划

如果目标函数或约束条件中至少有一个是非线性函数时的最优化问题就叫做非线性规划问题。

### 3.5.1  二次规划 (Quadratic Programming, QP)

二次规划是非线性规划中的一类特殊规划问题，如果目标函数是二次函数，约束函数是线性函数时，这就是一个二次规划问题。一个有n个变量与m个限制的二次规划问题可以用以下的形式描述。首先给定：

* 一个 $n$ 维的向量$g$
* 一个$n\times n$ 维的对称矩阵$H$（$x^{\top}Hx$是二次型）
* 一个$m\times n$ 维的矩阵$A$
* 一个$m$维的向量$b$

则此二次规划问题的目标即是在限制条件为$Ax \leqslant b$(不等式约束) 或$Ax = b$ (等式约束)的条件下，找一个$n$维的向量$x$ ，使得$\displaystyle f(x)=\frac{1}{2} x^{\top}H x + g^{\top}x$为最小。
可以看出QP问题的特点在于其目标函数。当$x$为一维向量时，问题变成了求二次函数的极值问题。如下图所示，二次函数具有唯一的极值，也是其最值，这是一个很理想的优化问题，能够实现快速求解，而且局部最优即为全局最优。
![[Pasted image 20240625160651.png]]
那么，当维数增大时，是否具有类似的性质呢？再此不做证明，直接给出结论：

* 如果$H$是*半正定矩阵*，那么$f(x)$是一个*凸函数*。相应的二次规划为*凸二次规划问题*；此时如果有局部最优解，那这个局部最优解就是全局最优解。但这个全局最小值可能是不唯一的，如下图所示。
* ![[Pasted image 20240625160725.png]]

如果$H$是*正定矩阵*，则该问题有唯一的全局最小值，如下图所示。
![[Pasted image 20240625160755.png]]

* 若$H$为非正定矩阵，则目标函数是有多个驻点和局部极小点的*NP难问题*。
* 如果$H=0$，二次规划问题就变成线性规划问题。

下面我们想一下为什么要引入二次规划，以及为什么二次规划问题被写成了上面那种标准形式。首先要明确两个概念，维度是自变量的个数，次数是自变量最高的阶数，两个不能弄混。我们解决问题的思路是将不熟悉的问题，转换成熟悉的问题。其中优化轨迹点是不熟悉的问题，但是求解多项式的极值是熟悉的问题。因此我们希望将复杂问题转换为一个与多项式求极值类似的问题。而求解多项式极值也要看多项式的次数，如果是一次，那就是直线，没什么好讨论的。如果是二次，那函数将有唯一的极值，也是最值，这是我们最想看到的。如果超过2次，那问题就复杂了。

多项式求极值是二维空间的问题，只有$x$和$y$两个变量。而运动规划的优化问题是高维的。高维空间的优化问题是十分复杂的，我们如果将其转换为一个类似于我们熟悉的多项式求极值问题，我们当然希望选择对优化来说最理想的二次。如果问题的维度也高，次数也高，就很难求解了。于是我们希望将问题转化为这样一个高维空间中，类似于二次函数求极值的问题，所以目标函数这样定义：
$$
f(x) = x^{\top}Hx + g^{\top}x. \tag{3.5.1}
$$

### 3.5.2  非线性规划的求解

类比线性规划的基本形式，我们把所有的线性方程约束中系数做成系数矩阵$A_{\text{eq}}$，等号右边的常数作为列向量$b_{\text{eq}}$；线性不等式约束中的系数矩阵$A$和不等号右边的常数$b$，为了方便起见通常将不等式统一为小于等于；变量$x$在向量$l_{b}$到$u_{b}$之间取值；非线性不等式和非线性方程分别用$C(x)$和$C_{\text{eq}}(x)$，则线性规划的标准形式如下所示：
$$
\begin{align}
\text{minimize}~& f(x) \\[0.5em]
\text{s.t.}~
& Ax \leqslant b\\
& C(x) \leqslant 0\\
& A_{\text{eq}}x = b_{\text{eq}}\\
& C_{\text{eq}}(x) = 0\\
& l_{b} \leqslant x \leqslant u_{b}
\end{align} \tag{3.5.2}
$$
我们仍然将问题统一为函数极小值问题，不等约束统一为小于等于。如果原问题是最大值或者有大于等于，那就乘$-1$进行取反即可。

> 注意：非线性规划中只要破坏了等式约束、不等约束和目标函数当中任何一个的线性就可以说是一个非线性规划。仅仅破坏一条问题的求解难度会上来很多。

从线性到非线性，多元函数可能初来乍到的同学并不一定理解。在高中我们说，函数是从一个集合（定义域）到另一个集合（值域）的一一对应的映射，那现在多元函数？不就变成多个集合到一个集合的映射了嘛？这，怎么也能叫一一对应呢？诶，这个时候你就注意了，多元函数仍然是一个集合到另一个集合的映射，只不过自变量的集合不是数集，而是点集，或者说是$n$维空间里面向量的集合。

举个例子，比如说一个地方的温度与海拔，海拔越高温度就越低，另外一天24小时的温度是中午高早晚低还呈现周期变化，那么气温就受到海拔和时间两个因素影响。我们不妨假定，这个地方的温度规律为$\displaystyle T = (40 - 25 \cos t)\left( 1 - \frac{h}{4} \right)$，可以做出一个如图2.4所示的曲面图：
![[Pasted image 20240625165652.png]]
<center>图2.4 气温、海拔与时间的关系图</center>

如果高中学过导数的同学可能知道，一元函数求极值的一个方法就是求导导数为$0$。对于多元函数也类似，如果是无约束就只是给了一个多元函数求极值，只需要针对每个变量分别求导数（我们把这个过程叫做求偏导），所有偏导为$0$解方程组得到的就是极值点的候选解。当然，我们有可能解出来的是$x_3=0$的这种极值解，这种情况下我们会通过二阶导数的符号去进一步判定。

> 注意：在求对某一个变量的偏导数的时候通常把其他变量视作常数，我们把这种策略叫主元策略（我想在中学阶段老师应该讲过）。

当我们碰上了有约束条件下的非线性函数求极值的时候，我们通常使用 Lagrange 法。例如，对于广义的含等式条件（先暂时只考虑等式问题）的极值问题：
$$
\begin{align}
\text{minimize}~& f(x) \\[0.5em]
\text{s.t.}~
& C_{i}(x) = 0, \quad i=1,\dots,n
\end{align} \tag{3.5.3}
$$
我们通过引入$n$个称之为**Lagrange 乘子**的常数把原问题改写为新的函数：
$$
\min L (x, \lambda) = f(x) + \sum\limits_{i=1}^{n} \lambda_{i}C_{i}(x). \tag{3.5.4}
$$
接下来就像解无约束极值一样对每个$x$和乘子求偏导即可解决问题。而当我们在问题中考虑不等条件，那么这个问题的求解策略其实类似，我们称其为**KKT条件**。对于问题
$$
\begin{align}
\text{minimize}~& f(x) \\[0.5em]
\text{s.t.}~
& h(x) = 0\\
& g(x) \leqslant 0,
\end{align} \tag{3.5.5}
$$
我们分别引入两个不同乘子，函数$L$将在$x$取得极值当且仅当它在下面的问题中取得极值：
$$
\begin{align}
\text{minimize}~& L(x, \lambda, \mu) = f(x) + \lambda h(x) + \mu g(x) \\[0.5em]
\text{s.t.}~
& \frac{ \partial L }{ \partial x } = 0\\
& \lambda \ne 0\\
& \mu \geqslant 0\\
& \mu g(x) = 0\\
& h(x) = 0\\
& g(x) \leqslant 0
\end{align} \tag{3.5.6}
$$
当然，如果想求的不是一个精确解而是一个近似的数值解，那么我们的方法同样有很多。除了在下一章中会介绍的一些数值方法外，Monte Carlo模拟几乎是用的最广泛的一种。

## 3.6  非线性规划的建模案例

在这一节中我们会看到一些非线性规划的建模案例。

### 3.6.1  商品选购优化

现在有三种产品，产品的收益与成本的关系分别为：
$$
\begin{cases}
P_{1} = 3 + 0.004x_{1} + 0.0025x_{1}^{2}, & 100 \leqslant x_{1} \leqslant 200\\
P_{2} = 4 - 0.02x_{2} + 0.0033 x_{2}^{2}, & 150 \leqslant x_{2} \leqslant 250\\
P_{3} = 6 + 0.0015x_{3}, & 150 \leqslant x_{3} \leqslant 300
\end{cases} \tag{3.6.1}
$$
假如你的手中有七百万作为本金，你应该如何投资使你的总收益最大？

```python
def func(x):
    return 10.5+0.3*x[0]+0.32*x[1]+0.32*x[2]+0.0007*x[0]**2+0.0004*x[1]**2+0.00045*x[2]**2
cons=({'type':'eq','fun':lambda x: x[0]+x[1]+x[2]-700})
b1,b2,b3=(100,200),(120,250),(150,300)
x_0=np.array([100,200,400])
res=minimize(func,x_0,method='SLSQP',constraints=cons,bounds=(b1,b2,b3))
print(res)

from sko.GA import GA
def func(x):
    return 10.5+0.3*x[0]+0.32*x[1]+0.32*x[2]+0.0007*x[0]**2+0.0004*x[1]**2+0.00045*x[2]**2
cons=lambda x: x[0]+x[1]+x[2]-700
b1,b2,b3=(100,200),(120,250),(150,300)
ga=GA(func=func,n_dim=3,size_pop=500,max_iter=500,constraint_eq=[cons],lb=[100,120,150],ub=[200,250,300])
best_x,best_y=ga.run()
print("best x:\n",best_x,"\nbest_y:\n",best_y)
```

教材中公式和代码有不一致的地方，1. 总收益公式和代码不一致，2. x2的边界下限公式和代码不一致。等待公式更新，代码应该是对的。 

![[Pasted image 20240625205151.png]]

### 3.6.2  工地选址

某公司有$6$个建筑工地要开工,每个工地的位置(用平面坐标系$a,b$表示,距离单位:千米)及水泥日用 量$d$(吨)由下表给出。规划设立两个料场位于$A$,$B$,日储量各为20吨。假设从料场到工地之间均有 直线道路相连，试确定料场的位置,并制定每天的供应计划,即从$A$,$B$两料场分别向各工地运送多少吨水泥,使总的吨千米数最小。

工地位置（a,b)及水泥日用量d

|     | 1    | 2    | 3    | 4    | 5   | 6    |
| :-- | :--- | :--- | :--- | :--- | :-- | ---- |
| a   | 1.25 | 8.75 | 0.5  | 5.75 | 3   | 7.25 |
| b   | 1.25 | 0.75 | 4.75 | 5    | 6.5 | 7.25 |
| d   | 3    | 5    | 4    | 7    | 6   | 11   |

这里的$x$是一个$16$维的向量，前四维表示两个料场的坐标，后面$12$个分别表示料场$1$到六个工地的运输量和料场$2$到六个工地的运输量。运输量之间需要满足限制。首先，料场$1$到六个工地的运输量之和与料场2到六个工地的运输量之和都不能超过$20$吨，这是存量的限制；其次，每个工地从两个料场获取的运输量之和得等于自己的一个需求量。这里其实如果把每个工地的限制看作一个大于等于也是说得通的，但我们这里为了求解方便把这一部分看作等式约束也是没问题的。
先建立 一个目标函数: 假设$m_{i,j}$为第$j$个水泥料场对第$i$的工地的供应水泥量，$x_j$为第$j$个水泥料场的横坐标，$y_i$为第$j$个水泥料场的纵坐标，$a_i$为第$i$个工地的横坐标，$b_i$为第$i$个工地的纵坐标。目标函数就是建立吨千米水泥的计算函数。
$$
\begin{align}
\text{minimize}~& \sum\limits_{i=1}^{6} \sum\limits_{j=1}^{2} m_{i,j}\sqrt{ (x_{j} - a_{i})^{2} + (y_{j} - b_{i})^{2} } \\[0.5em]
\end{align} \tag{3.6.2.1}
$$
列举约束条件
1. 水泥料场供应量每天不超过20吨($m_{i,j}$为第$j$个水泥料场对第$i$的工地的供应水泥量)。
2. 各地水泥每日需求数，必须满足（供应与需求相等,$m_{i,j}$为第$j$个水泥料场对第$i$的工地的供应水泥量,$d_i$为第$i$个工地对水泥的需求量）。
3. 非负约束，水泥供应量必须都是非负($x_j$为第$j$个水泥料场的横坐标，$y_i$为第$j$个水泥料场的纵坐标)。
4. 非负约束，坐标必须都是非负数($m_{i,j}$为第$j$个水泥料场对第$i$的工地的供应水泥量)。

$$
\begin{align}
\text{s.t.}~
& \sum\limits_{i=1}^{6} m_{i,j} \leqslant 20, \quad j=1,2\\
& \sum\limits_{j=1}^{2} m_{i,j} = d_{i}, \quad i=1,2,\dots,6\\
& m_{i,j} \geqslant 0, \quad \forall i,j\\
& x_{1}, x_{2}, y_{1}, y_{2} \geqslant 0
\end{align} \tag{3.6.2.2}
$$

因此整个数据模型为：
$$
\begin{align}
\text{minimize}~& \sum\limits_{i=1}^{6} \sum\limits_{j=1}^{2} m_{i,j}\sqrt{ (x_{j} - a_{i})^{2} + (y_{j} - b_{i})^{2} } \\[0.5em]
\text{s.t.}~
& \sum\limits_{i=1}^{6} m_{i,j} \leqslant 20, \quad j=1,2\\
& \sum\limits_{j=1}^{2} m_{i,j} = d_{i}, \quad i=1,2,\dots,6\\
& m_{i,j} \geqslant 0, \quad \forall i,j\\
& x_{1}, x_{2}, y_{1}, y_{2} \geqslant 0
\end{align} \tag{3.6.2}
$$
这里的$x$是一个$16$维的向量，前四维表示两个料场的坐标，后面$12$个分别表示料场$1$到六个工地的运输量和料场$2$到六个工地的运输量。运输量之间需要满足限制。首先，料场$1$到六个工地的运输量之和与料场2到六个工地的运输量之和都不能超过$20$吨，这是存量的限制；其次，每个工地从两个料场获取的运输量之和得等于自己的一个需求量。这里其实如果把每个工地的限制看作一个大于等于也是说得通的，但我们这里为了求解方便把这一部分看作等式约束也是没问题的。

```python
def tkm(x):
    s=0
    j=3
    a=[1,25,8.75,0.5,5.75,3,7.25]
    b=[1.25,0.75,4.75,5,6.5,7.25]
    for i in range(6):
        s+=x[j+1]*np.sqrt((x[0]-a[i])**2+(x[1]-b[i])**2)+x[j+2]*np.sqrt((x[2]-a[i])**2+(x[3]-b[i])**2)
        j+=2
    return s
```

这里教材的代码有点问题，参考下面等式和不等式约束，这里的x[j+1],x[j+2]的下标错了，应该是+1，+7，同时j的步进为1。
(a 的第一个元素是1.25 不是“1，25”，应该是输入法的小问题)

```python
def tkm(x):
    s=0
    j=3
    a=[1.25,8.75,0.5,5.75,3,7.25]
    b=[1.25,0.75,4.75,5,6.5,7.25]
    for i in range(6):
        s+=x[j+1]*np.sqrt((x[0]-a[i])**2+(x[1]-b[i])**2)+x[j+7]*np.sqrt((x[2]-a[i])**2+(x[3]-b[i])**2)
        j+=1
    return s
```

教材中等式、不等式约束代码
```python
lccons=({'type':'eq','fun':lambda x: x[4]+x[10]-3},
        {'type':'eq','fun':lambda x: x[5]+x[11]-5},
        {'type':'eq','fun':lambda x: x[6]+x[12]-7},
        {'type':'eq','fun':lambda x: x[7]+x[13]-7},
        {'type':'eq','fun':lambda x: x[8]+x[14]-6},
        {'type':'eq','fun':lambda x: x[9]+x[15]-11},
        {'type':'ineq','fun':lambda x: x[4]+x[5]+x[6]+x[7]+x[8]+x[9]-20},
        {'type':'ineq','fun':lambda x: x[10]+x[11]+x[12]+x[13]+x[14]+x[15]-20})
b=((0,None),(0,None),(0,None),(0,None),(0,None),(0,None),(0,None),(0,None),(0,None),(0,None),(0,None),(0,None),(0,None),(0,None),(0,None),(0,None))
x_0=np.ones((16,1))
res=minimize(tkm,x_0,method='SLSQP',constraints=lccons,bounds=b)
print(res.x)
```
有笔误，第三个站点的d应该是4，而不是7（这里应该是笔误），真是参考这里代码，发现之前代码的下标和步进问题。

```python

import numpy as np
from scipy.optimize import minimize

# 定义全局变量 a 和 b
a = [1.25, 8.75, 0.5, 5.75, 3, 7.25]
b = [1.25, 0.75, 4.75, 5, 6.5, 7.25]

# 定义目标函数 tkm
def tkm(x):
    s = 0
    j = 3
    for i in range(6):
        s += x[j+1] * np.sqrt((x[0]-a[i])**2 + (x[1]-b[i])**2) + x[j+7] * np.sqrt((x[2]-a[i])**2 + (x[3]-b[i])**2)
        j += 1
    return s

# 定义等式和不等式约束
lccons = [
    {'type': 'eq', 'fun': lambda x: x[4] + x[10] - 3},
    {'type': 'eq', 'fun': lambda x: x[5] + x[11] - 5},
    {'type': 'eq', 'fun': lambda x: x[6] + x[12] - 4},
    {'type': 'eq', 'fun': lambda x: x[7] + x[13] - 7},
    {'type': 'eq', 'fun': lambda x: x[8] + x[14] - 6},
    {'type': 'eq', 'fun': lambda x: x[9] + x[15] - 11},
    {'type': 'ineq', 'fun': lambda x: 20 - (x[4] + x[5] + x[6] + x[7] + x[8] + x[9])},
    {'type': 'ineq', 'fun': lambda x: 20 - (x[10] + x[11] + x[12] + x[13] + x[14] + x[15])}
]

# 定义变量的边界
bounds_list = [(0, 10)] * 16

# 初始猜测值
x_0 = np.ones(16)

# 使用SLSQP方法求解最小化问题
res = minimize(tkm, x_0, method='SLSQP', constraints=lccons, bounds=bounds_list, options={'maxiter': 1000})

# 打印优化结果
print("Optimization successful:", res.success)
print("Optimized x values:", res.x)

# 计算最接近点的函数
def find_closest_point(x, a, b):
    min_distance = float('inf')
    closest_point = None
    for i in range(len(a)):
        distance = np.sqrt((x[0] - a[i])**2 + (x[1] - b[i])**2)
        if distance < min_distance:
            min_distance = distance
            closest_point = (a[i], b[i])
    return closest_point

#水泥料场1,保留四位小数
print("水泥料场1: ({:.4f}, {:.4f})".format(res.x[0], res.x[1]))
closest_point_a = find_closest_point(res.x[:2], a, b)
print("最接近的点是:", closest_point_a)

#水泥料场1,保留四位小数
print("水泥料场2: ({:.4f}, {:.4f})".format(res.x[2], res.x[3]))
closest_point_b = find_closest_point(res.x[2:4], a, b)
print("最接近的点是:", closest_point_b)

ss = tkm(res.x)
print(f"最小吨千米数 ss =", ss)

# 计算 x 中索引从4到9的元素的合计 (A料场供应量)
sum_from_a = np.sum(res.x[4:10])
print("水泥料场1总供应量:", sum_from_a)

# 计算 x 中索引从10到15的元素的合计 (B料场供应量)
sum_from_b = np.sum(res.x[10:16])
print("水泥料场2总供应量:", sum_from_b)

# 打印每个工地的供应计划
for i in range(6):
    print(f"工地{i+1}的供应计划: 水泥料场1 {res.x[i+4]:.2f}吨, 水泥料场2 {res.x[i+10]:.2f}吨")

```

输出结果是

```python 
Optimization successful: True
Optimized x values: [5.75000384 5.00000051 5.7499969  5.00000408 1.49606425 2.52296726
 1.970425   3.46133598 2.96322369 5.50880855 1.50393575 2.47703274
 2.029575   3.53866402 3.03677631 5.49119145]
水泥料场1: (5.7500, 5.0000)
最接近的点是: (5.75, 5)
水泥料场2: (5.7500, 5.0000)
最接近的点是: (5.75, 5)
最小吨千米数 ss = 113.14843547078846
水泥料场1总供应量: 17.922824719429425
水泥料场2总供应量: 18.077175280570586
工地1的供应计划: 水泥料场1 1.50吨, 水泥料场2 1.50吨
工地2的供应计划: 水泥料场1 2.52吨, 水泥料场2 2.48吨
工地3的供应计划: 水泥料场1 1.97吨, 水泥料场2 2.03吨
工地4的供应计划: 水泥料场1 3.46吨, 水泥料场2 3.54吨
工地5的供应计划: 水泥料场1 2.96吨, 水泥料场2 3.04吨
工地6的供应计划: 水泥料场1 5.51吨, 水泥料场2 5.49吨
```

上述代码使用Claude-3.5-Sonnet优化并重构。
这个优化后的代码有以下改进：
1. 使用NumPy数组来存储工地坐标和需求量，提高了计算效率。
2. 重构了目标函数，使用向量化操作来计算距离和总吨千米数，提高了效率。
3. 将约束条件整合为两个函数，使代码更简洁。
4. 使用NumPy的线性代数函数来计算距离，提高了效率和可读性。
5. 添加了详细的注释，解释了每个函数和主要步骤的作用。
6. 优化了输出格式，使结果更易读。

```python

import numpy as np
from scipy.optimize import minimize

# 定义工地坐标
SITES = np.array([
    [1.25, 1.25], [8.75, 0.75], [0.5, 4.75],
    [5.75, 5], [3, 6.5], [7.25, 7.25]
])

# 定义工地需求量
DEMANDS = np.array([3, 5, 4, 7, 6, 11])

# 定义最大供应量
MAX_SUPPLY = 20

def objective_function(x):
    """
    目标函数：计算总吨千米数
    x: 优化变量，包含料场位置和供应量
    """
    factory1 = x[:2]
    factory2 = x[2:4]
    supplies1 = x[4:10]
    supplies2 = x[10:16]
    
    distances1 = np.linalg.norm(SITES - factory1, axis=1)
    distances2 = np.linalg.norm(SITES - factory2, axis=1)
    
    return np.sum(supplies1 * distances1 + supplies2 * distances2)

def equality_constraints(x):
    """
    等式约束：每个工地的总供应量等于其需求量
    """
    return x[4:10] + x[10:16] - DEMANDS

def inequality_constraints(x):
    """
    不等式约束：每个料场的总供应量不超过最大供应量
    """
    return np.array([
        MAX_SUPPLY - np.sum(x[4:10]),
        MAX_SUPPLY - np.sum(x[10:16])
    ])

def find_closest_point(point):
    """
    找到最接近给定点的工地
    """
    distances = np.linalg.norm(SITES - point, axis=1)
    closest_index = np.argmin(distances)
    return tuple(SITES[closest_index])

# 定义约束条件
constraints = [
    {'type': 'eq', 'fun': equality_constraints},
    {'type': 'ineq', 'fun': inequality_constraints}
]

# 定义变量的边界
bounds = [(0, 10)] * 16

# 初始猜测值
x0 = np.ones(16)

# 使用SLSQP方法求解最小化问题
result = minimize(objective_function, x0, method='SLSQP', 
                  constraints=constraints, bounds=bounds, 
                  options={'maxiter': 1000})

# 打印优化结果
print("优化成功:", result.success)
print("优化后的变量值:", result.x)

# 打印料场位置和最接近的工地
for i in range(2):
    factory = result.x[i*2:i*2+2]
    closest = find_closest_point(factory)
    print(f"水泥料场{i+1}: ({factory[0]:.4f}, {factory[1]:.4f})")
    print(f"最接近的点是: {closest}")

# 打印最小吨千米数
print(f"最小吨千米数: {result.fun:.4f}")

# 打印每个料场的总供应量
for i in range(2):
    total_supply = np.sum(result.x[4+i*6:10+i*6])
    print(f"水泥料场{i+1}总供应量: {total_supply:.2f}")

# 打印每个工地的供应计划
for i in range(6):
    supply1 = result.x[i+4]
    supply2 = result.x[i+10]
    print(f"工地{i+1}的供应计划: 水泥料场1 {supply1:.2f}吨, 水泥料场2 {supply2:.2f}吨")

```

优化后的输出
```python

优化成功: True
优化后的变量值: [5.75000384 5.00000051 5.7499969  5.00000408 1.49606425 2.52296726
 1.970425   3.46133598 2.96322369 5.50880855 1.50393575 2.47703274
 2.029575   3.53866402 3.03677631 5.49119145]
水泥料场1: (5.7500, 5.0000)
最接近的点是: (np.float64(5.75), np.float64(5.0))
水泥料场2: (5.7500, 5.0000)
最接近的点是: (np.float64(5.75), np.float64(5.0))
最小吨千米数: 113.1484
水泥料场1总供应量: 17.92
水泥料场2总供应量: 18.08
工地1的供应计划: 水泥料场1 1.50吨, 水泥料场2 1.50吨
工地2的供应计划: 水泥料场1 2.52吨, 水泥料场2 2.48吨
工地3的供应计划: 水泥料场1 1.97吨, 水泥料场2 2.03吨
工地4的供应计划: 水泥料场1 3.46吨, 水泥料场2 3.54吨
工地5的供应计划: 水泥料场1 2.96吨, 水泥料场2 3.04吨
工地6的供应计划: 水泥料场1 5.51吨, 水泥料场2 5.49吨

```


### 3.6.3  职称晋级与评审规划

某单位在考虑本单位职工的升级调薪方案时要求相关部门遵守以下的规定：
* 年工资总额不超过$1500000$元；
* 每级的人数不超过定编规定的人数；
* II、III级的升级面尽可能达到现有人数的$20\%$；
* III级不足编制的人数可录用新职工，又I级职工中$10\%$要退休。
相关资料汇总于表中，请为单位领导拟定一个满足要求的调资方案。

| 等级  | 工资（元/年） | 现有人数 | 编制人数 |
| :-: | :-----: | :--: | :--: |
|  I  | $50000$ | $10$ | $12$ |
| II  | $30000$ | $12$ | $15$ |
| III | $2000$  | $15$ | $15$ |
| 合计  |         | $37$ | $42$ |

为了考虑选取最优的调资方案，需要考虑三个约束条件，显然前两个约束条件为*刚性约束*，而第三个约束条件为*柔性约束*。分别建立目标约束：设由II晋升为I的人数为$x_{1}$，由III晋升为II的人数为$x_2$，招聘为III的人数为$x_3$，$d_n^-$为未满误差，$d_n^+$为过盈误差，其中$n=1,2,3,4,5$。 
为保证调资后的年工资预算仍在指标范围内：
$$
\begin{align}
\text{minimize}~& d_{1}^{+} \\[0.5em]
\text{s.t.}~
& 50000(9 + x_{1}) + 30000(12 - x_{1}+x_{2}) + 20000(15 - x_{2} + x_{3}) + d_{1}^{-} - d_{1}^{+} = 1500000
\end{align} \tag{3.6.3}
$$
每一级人数不超过定编规定人数：
$$
\begin{align}
\text{minimize}~& d_{2}^{+} + d_{3}^{+} + d_{4}^{+} \\[0.5em]
\text{s.t.}~
& 9 + x_{1} + d_{2}^{-} - d_{2}^{+} = 12\\
& 12 - x_{1} + x_{2} + d_{3}^{-} - d_{3}^{+} = 15\\
& 15 - x_{2} + x_{3} + d_{4}^{-} - d_{4}^{+} = 15\\
\end{align} \tag{3.6.4}
$$
II，III的升级面尽量达到现有人数的$20\%$：
$$
\begin{align}
\text{minimize}~& d_{5}^{-} - d_{5}^{+} + d_{6}^{-} - d_{6}^{+} \\[0.5em]
\text{s.t.}~
& x_{1} + d_{5}^{-} - d_{5}^{+} = 3\\
& x_{2} + d_{6}^{-} - d_{6}^{+} = 3
\end{align} \tag{3.6.5}
$$
最终得到的目标函数与约束如下：
$$
\begin{align}
\text{minimize}~& p_{1}\cdot(d_{1}^{+}) + p_{2}\cdot(d_{2}^{+} + d_{3}^{+} + d_{4}^{+}) + p_{3}\cdot(d_{5}^{-} - d_{5}^{+} + d_{6}^{-} - d_{6}^{+}) \\[0.5em]
\text{s.t.}~
& 50000(9 + x_{1}) + 30000(12 - x_{1}+x_{2}) + 20000(15 - x_{2} + x_{3}) + d_{1}^{-} - d_{1}^{+} = 1500000\\
& 9 + x_{1} + d_{2}^{-} - d_{2}^{+} = 12\\
& 12 - x_{1} + x_{2} + d_{3}^{-} - d_{3}^{+} = 15\\
& 15 - x_{2} + x_{3} + d_{4}^{-} - d_{4}^{+} = 15\\
& x_{1} + d_{5}^{-} - d_{5}^{+} = 3\\
& x_{2} + d_{6}^{-} - d_{6}^{+} = 3\\
& x_1, x_2, x_3 &\in \mathbb{Z}^+ \\
& d_2^+, d_2^-, d_3^+, d_3^-, d_4^+, d_4^-, d_5^+, d_5^-, d_6^+, d_6^- &\in \mathbb{Z}^+  \\
& d_1^+, d_1^- &\in \mathbb{R}^+\\
\end{align} \tag{3.6.6}
$$


其中$p_{1}, p_{2}, p_{3}$是权重值。

我们在这个例子中，应该是更看重预算超出而非不足，更看重人员超出，而非不足，所以在目标函数中，并不会加入整体预算的未满误差和人员岗位的未满误差。
教材代码如下：
```python
from scipy.optimize import linprog
c=np.array([0,0,0,0,1,0,1,0,1,0,1,-1,1,-1,1])
Aeq=np.array([[20000,10000,20000,-1,1,0,0,0,0,0,0,0,0,0,0],
              [1,0,0,0,0,-1,1,0,0,0,0,0,0,0,0],
              [-1,1,0,0,0,0,0,-1,1,0,0,0,0,0,0],
              [0,-1,1,0,0,0,0,0,0,-1,1,0,0,0,0],
              [1,0,0,0,0,0,0,0,0,0,0,-1,1,0,0],
              [0,1,0,0,0,0,0,0,0,0,0,0,0,-1,1]])
beq=np.array([[300000,3,3,0,3,3]])
bounds=[(0,10)]*15
res=linprog(c,None,None,Aeq,beq,bounds)
res
```

目标函数是：
$$
\begin{align}
\text{minimize}~& p_{1}\cdot(d_{1}^{+}) + p_{2}\cdot(d_{2}^{+} + d_{3}^{+} + d_{4}^{+}) + p_{3}\cdot(d_{5}^{-} - d_{5}^{+} + d_{6}^{-} - d_{6}^{+}) \\[0.5em]
\end{align} 
$$
假如权重$p_{1}, p_{2}, p_{3}$ 都是1，目标函数简化如下：
$$
\begin{align}
\text{minimize}~& d_{1}^{+} + d_{2}^{+} + d_{3}^{+} + d_{4}^{+} + d_{5}^{-} - d_{5}^{+} + d_{6}^{-} - d_{6}^{+} \\[0.5em]
\end{align} 
$$
完整的变量共计15个，我们按照如下次序构建c
注：向量c和教材中不一致，教材中c有点问题，他和Aeq的变量次序有矛盾，需要修改。
```python
# 向量c是按照变量顺序 `x1, x2, x3, d1-, d1+, d2-, d2+, d3-, d3+, d4-, d4+, d5-, d5+, d6-, d6+` 来构建
# c = np.array([x1, x2, x3, d1-, d1+, d2-, d2+, d3-, d3+, d4-, d4+, d5-, d5+, d6-, d6+])
#                0   0   0   0    1    0    1    0    1    0    1    1    -1    1    -1
c = np.array([0,0,0,0,1,0,1,0,1,0,1,-1,1,-1,1])
# 和教材c不一致，结合教材中Aeq的次序，应该用上述c
```

等式约束Aeq的构建过程

$$
\begin{align}
\text{s.t.}~
& 50000(9 + x_{1}) + 30000(12 - x_{1}+x_{2}) + 20000(15 - x_{2} + x_{3}) + d_{1}^{-} - d_{1}^{+} = 1500000\\
& 9 + x_{1} + d_{2}^{-} - d_{2}^{+} = 12\\
& 12 - x_{1} + x_{2} + d_{3}^{-} - d_{3}^{+} = 15\\
& 15 - x_{2} + x_{3} + d_{4}^{-} - d_{4}^{+} = 15\\
& x_{1} + d_{5}^{-} - d_{5}^{+} = 3\\
& x_{2} + d_{6}^{-} - d_{6}^{+} = 3\\
& x_1, x_2, x_3 &\in \mathbb{Z}^+ \\
& d_2^+, d_2^-, d_3^+, d_3^-, d_4^+, d_4^-, d_5^+, d_5^-, d_6^+, d_6^- &\in \mathbb{Z}^+  \\
& d_1^+, d_1^- &\in \mathbb{R}^+\\
\end{align} \tag{3.6.6}
$$
将上述等式展开后，将如下：
$$
\begin{align}
\text{s.t.}~
& 20000x_{1} + 10000x_{2} + 20000x_{3} + d_{1}^{-} - d_{1}^{+} = 300000\\
& x_{1} + d_{2}^{-} - d_{2}^{+} = 3\\
& - x_{1} + x_{2} + d_{3}^{-} - d_{3}^{+} = 3\\
& - x_{2} + x_{3} + d_{4}^{-} - d_{4}^{+} = 0\\
& x_{1} + d_{5}^{-} - d_{5}^{+} = 3\\
& x_{2} + d_{6}^{-} - d_{6}^{+} = 3\\
& x_1, x_2, x_3 &\in \mathbb{Z}^+ \\
& d_2^+, d_2^-, d_3^+, d_3^-, d_4^+, d_4^-, d_5^+, d_5^-, d_6^+, d_6^- &\in \mathbb{Z}^+  \\
& d_1^+, d_1^- &\in \mathbb{R}^+\\
\end{align} \tag{3.6.6}
$$
从上到下，一次按照变量顺序 `x1, x2, x3, d1-, d1+, d2-, d2+, d3-, d3+, d4-, d4+, d5-, d5+, d6-, d6+`构建Aeq矩阵。
分别是
```python
Aeq=np.array([[20000,10000,20000,-1,1,0,0,0,0,0,0,0,0,0,0],
              [1,0,0,0,0,-1,1,0,0,0,0,0,0,0,0],
              [-1,1,0,0,0,0,0,-1,1,0,0,0,0,0,0],
              [0,-1,1,0,0,0,0,0,0,-1,1,0,0,0,0],
              [1,0,0,0,0,0,0,0,0,0,0,-1,1,0,0],
              [0,1,0,0,0,0,0,0,0,0,0,0,0,-1,1]])
```
beq向量应该是上述展开后的右侧：
$$
\begin{align}\mathbf{beq} = \begin{bmatrix}
300000 \\
3 \\
3 \\
0 \\
3 \\
3
\end{bmatrix}
\end{align}
$$
教材中创建的是一个二维数组，在使用 `scipy.optimize.linprog` 函数时，`beq` 参数应该是一个一维数组，因为它代表等式约束的右侧常数。如果使用 `beq=np.array([[300000,3,3,0,3,3]])`，那么 `linprog` 函数会期望 `Aeq` 是一个二维数组，其中每一行对应 `beq` 中的一个元素，这通常不是我们想要的。因此，为了避免混淆和潜在的错误，应该使用一维数组来表示 `beq`。

>1. `beq=np.array([[300000,3,3,0,3,3]])` 创建的是一个二维数组，其中包含一个元素，这个元素本身是一个一维数组 `[300000,3,3,0,3,3]`。这个二维数组的形状是 `(1, 6)`，表示它有一个行和六个列。
>2. `beq=np.array([300000,3,3,0,3,3])` 创建的是一个一维数组，直接包含六个元素：`300000, 3, 3, 0, 3, 3`。这个一维数组的形状是 `(6,)`，表示它有六个元素。
    

代码修改如下：
```python 
import numpy as np
from scipy.optimize import linprog

# 定义权重
p1, p2, p3 = 1, 1, 1  # 可以根据需要调整权重

# 定义目标函数系数
# 猜测 向量c是按照变量顺序 `x1, x2, x3, d1-, d1+, d2-, d2+, d3-, d3+, d4-, d4+, d5-, d5+, d6-, d6+` 来构建向量
# c = np.array([x1, x2, x3, d1-, d1+, d2-, d2+, d3-, d3+, d4-, d4+, d5-, d5+, d6-, d6+])
#                0   0   0   0    1    0    1    0    1    0    1    1    -1    1    -1
# 目标函数为：minimize c @ x，其中 @ 表示矩阵乘法
c = np.array([0,0,0,0,1,0,1,0,1,0,1,1,-1,1,-1])

# 定义等式约束矩阵Aeq，每一行对应一个等式约束
# 等式约束的形式为：Aeq @ x = beq
Aeq=np.array([[20000,10000,20000,-1,1,0,0,0,0,0,0,0,0,0,0],
              [1,0,0,0,0,-1,1,0,0,0,0,0,0,0,0],
              [-1,1,0,0,0,0,0,-1,1,0,0,0,0,0,0],
              [0,-1,1,0,0,0,0,0,0,-1,1,0,0,0,0],
              [1,0,0,0,0,0,0,0,0,0,0,-1,1,0,0],
              [0,1,0,0,0,0,0,0,0,0,0,0,0,-1,1]])

# 定义等式约束右侧常数beq，这些常数是等式约束的右侧值
beq=np.array([300000,3,3,0,3,3])

# 定义变量的界限，每个变量都有一个下界和上界
# 这里我们假设所有变量的下界为0，上界为10
bounds=[(0,10)]*15

# 使用linprog函数求解线性规划问题
# 参数c为目标函数系数，A_eq和b_eq为等式约束，bounds为变量界限
res = linprog(c, A_eq=Aeq, b_eq=beq, bounds=bounds)

print(res)

```

```python
#output
        message: Optimization terminated successfully. (HiGHS Status 7: Optimal)
        success: True
         status: 0
            fun: 2.333333333333333
              x: [ 2.333e+00  5.333e+00 ...  2.333e+00  0.000e+00]
            nit: 4
          lower:  residual: [ 2.333e+00  5.333e+00 ...  2.333e+00
                              0.000e+00]
                 marginals: [ 0.000e+00  0.000e+00 ...  0.000e+00
                              0.000e+00]
          upper:  residual: [ 7.667e+00  4.667e+00 ...  7.667e+00
                              1.000e+01]
                 marginals: [ 0.000e+00  0.000e+00 ...  0.000e+00
                              0.000e+00]
          eqlin:  residual: [ 0.000e+00  0.000e+00  0.000e+00  0.000e+00
                              0.000e+00  0.000e+00]
                 marginals: [ 3.333e-05  1.000e+00  6.667e-01 -0.000e+00
                             -1.000e+00 -1.000e+00]
        ineqlin:  residual: []
                 marginals: []
 mip_node_count: 0
 mip_dual_bound: 0.0
        mip_gap: 0.0
```

## 3.7  整数规划与指派问题

### 3.7.1  整数规划的基本概念

离散和连续是一对重要的概念。这一对概念其实非常好理解：比如说，连续的变量取值是连续的实数，取值可以是任意的浮点数（小数），但离散变量取值是不连续的，是有间隔的。离散量的取值往往是整数，也可能是有限的取值。

离散优化的例子其实也很简单，如果把前面的线性规划或者非线性规划当中加上一条约束：自变量取整数，这个问题就开始有意思了。可能最优解是一个全浮点数，但加上整数约束以后究竟在哪个整数点上取到最优解那还真说不好，你如果用枚举的方式去解那复杂度是成倍上涨。我们想，一定有更快的求解策略。

另一类离散优化的典型例子是匹配问题和组合优化问题，比如有$100$个人匹配$100$项任务，百配百就有五千种匹配模式。而这么多的匹配模式中究竟哪一个是最优解呢？那就得在五千种匹配模式中搜索，变量就是某一个人是否匹配某一项任务，取值只能是$\{0,1\}$。所以这就是一种离散优化。

### 3.7.2  分支定界法

同单纯形法与Monte Carlo法之于线性规划，解整数规划的基础原理其实更多。最典型的两种算法就是**分支定界法**和**割平面法**。

分支定界法是一种经典的搜索算法，这里把它用在规划当中主要是为了对上下界进行**搜索**。分支定界本质上是构造一棵搜索树进行上下界搜索，它会把问题的搜索空间组织成一棵树，而分支就是从根出发将原始问题按照整数约束去分支为左子树和右子树，通过不断检查子树的上下界去搜索最优解的过程。

**例3.7** 求规划的最优解。

首先我们忽略取值$\{0,1\}$这个条件，把它就当做一个取值范围$[0,1]$之间的线性规划去做，它肯定是有最优解的，这毋庸置疑。现在，我们从$x_3$开始分支，分别按取$0$和取$1$去对原始问题进行划分。如果$x_3$取值为$1$，那么原始问题变成了$7x_1+8x_2\leqslant 7$的条件下最大化$x_1+x_2+1$；如果取值为$0$那么原始问题变成了$7x_1+8x_2\leqslant 14$的条件下最大化$x_1+x_2$。然后我们分别计算两边的最优解，两边都可能存在最优整数解于是对这两种情况再进行划分。每划分一次我们就会对同一层的子问题求解对应的线性规划（把整数条件换成区间条件）观察谁最小谁可分，到最后遍历完成就得到了最优解。

![[Pasted image 20240626172216.png]]

> 注意：我们每经过一层就会更新一个线性规划的最优解（也可以叫*松弛解*），在根节点我们将它设置为负无穷，而在子节点中只要能够比上一次的最优解更优我们就会更新这个最优解。比如说在第三层，节点4的最优解$2$就是最优，而节点6的最优解$1$和节点7的最优解$1.8571$再怎么分不会比节点4更优，所以我们下一步只对节点4分支并按照这一分支为子问题定界。

```python
import math
from scipy.optimize import linprog
import sys

def integerPro(c, A, b, Aeq, beq, t=1.0E-8):
    res = linprog(c, A_ub=A, b_ub=b, A_eq=Aeq, b_eq=beq)
    bestVal = sys.maxsize  # 很大一个数
    bestX = res.x
    if not (type(res.x) is float or res.status != 0):
        bestVal = sum([x * y for x, y in zip(c, bestX)])
    if all(((x - math.floor(x)) <= t or (math.ceil(x) - x) <= t) for x in bestX):
        return bestVal, bestX
    else:
        ind = [i for i, x in enumerate(bestX) if (x - math.floor(x)) > t and (math.ceil(x) - x) > t][0]
        newCon1 = [0] * len(A[0])
        newCon2 = [0] * len(A[0])
        newCon1[ind] = -1
        newCon2[ind] = 1
        newA1 = A.copy()
        newA2 = A.copy()
        newA1.append(newCon1)
        newA2.append(newCon2)
        newB1 = b.copy()
        newB2 = b.copy()
        newB1.append(-math.ceil(bestX[ind]))
        newB2.append(math.floor(bestX[ind]))
        r1 = integerPro(c, newA1, newB1, Aeq, beq)
        r2 = integerPro(c, newA2, newB2, Aeq, beq)
        if r1[0] < r2[0]:
            return r1
        else:
            return r2
if __name__ == '__main__':
    c = [3, 4, 1]
    A = [[-1, -6, -2], [-2, 0, 0]]
    b = [-5, -3]
    Aeq = [[0, 0, 0]]
    beq = [0]
    print(integerPro(c, A, b, Aeq, beq))
```

### 3.7.3  指派问题与匈牙利法

0-1规划是整数规划中最特殊的一种。它的限制不仅仅是要求变量是整数，而且只能是0或1，故而名曰0-1规划。事实上，在数学建模竞赛当中，0-1规划可以说是最常见的整数规划，是学习的重点。指派问题又是怎么一回事呢？我们可以看到这样一个例子：

**例3.8** 现在有4个人$\{A,B,C,D\}$可以做四项工作$\{1,2,3,4\}$，他们每个人只能做一项工作，所需要的时间按照表2.3给出：

| 时间  | 1   | 2   | 3   | 4   |
| :-- | :-- | :-- | :-- | :-- |
| A   | 6   | 7   | 11  | 2   |
| B   | 4   | 5   | 9   | 8   |
| C   | 3   | 1   | 10  | 4   |
| D   | 5   | 9   | 8   | 2   |
把四个人与$4$项工作对应的$4\cdot4=16$项安排作为决策变量，变量取值为$\{ 0,1 \}$，表示某个人是否执行某项工作。一个人只能做一项工作，一项工作也只能一个人来做，比如对$A$而言，$A$如果做了$2$就不能做$1,3,4$，所以$A$匹配的四个变量只能有一个是$1$其余三个都是$0$。同样地，对任务$2$而言如果它被安排给了$A$那么$B,C,D$也都不能去做，所以任务$2$匹配的四个变量也只能一个是$1$其余三个是$0$。由此，我们给出定义：
$$
\begin{align}
\text{minimize}~& f(x) = \sum\limits_{i=1}^{4} \sum\limits_{j=1}^{4} x_{i,j}T_{i,j} \\[0.5em]
\text{s.t.}~
& \sum\limits_{i=1}^{4} x_{i,j} = 1, \quad \forall j\\
& \sum\limits_{j=1}^{4} x_{i,j} = 1, \quad \forall i\\
& x_{i,j} \in \{ 0,1 \}, \quad \forall i,j.
\end{align} \tag{3.7.1}
$$
指派问题和0-1规划的解法可以从matlab的整数规划函数中进行约束，但还有一种经典的算法可以解0-1规划。这个方法被称作匈牙利法。匈牙利法的操作比较有趣，对于时间排布表，首先将每行减去当前行的最小值，然后将每一列的值减去当前列的最小值。接下来一步比较有趣，需要用最少的水平线和竖直线覆盖所有的$0$项。如果线条总数为$4$那么算法停止，给出指派方案；如果少于4条那么则计算没有被覆盖的最小值，将没有被覆盖的每行减去最小值，被覆盖的每列加上最小值，然后重新进行覆盖。整个过程如图![[Pasted image 20240626184843.png]]


```python
from scipy.optimize import linear_sum_assignment
import numpy as np
T=np.array([[25,29,31,42],[39,38,26,20],[34,27,28,40],[24,42,36,23]])
row_ind,col_ind=linear_sum_assignment(T)
print(row_ind)
print(col_ind)
print(T[row_ind,col_ind])
print(T[row_ind,col_ind].sum())
```

## 3.8  使用Scipy和Cvxpy解决规划问题

Python 提供了多种库和工具来解决线性规划问题，如 scipy、cvxpy等。本节将介绍如何使用这些库来解决线性规划问题，并给出示例代码和运行结果。

### 3.8.1  使用scipy求解函数优化问题

在 `scipy.optimize` 模块中，提供了多种用于非线性规划问题的方法，适用于不同类型的问题：
* `brent()`: 适用于单变量无约束优化问题，结合了*Newton 法*和*二分法*。
* `fmin()`: 适用于多变量无约束优化问题，采用*单纯形法*，只需利用函数值，无需函数的导数或二阶导数。

* `leastsq()`: 用于解决非线性*最小二乘*问题，用于求解非线性最小二乘拟合问题。
* `minimize()`: 适用于约束优化问题，利用 *Lagrange 乘子法*将约束优化问题转化为无约束优化问题。

`minimize(fun, x_0[, args, method, jac, hess, ...])`：用于对一个或多个变量的标量函数进行最小化。

**对于无约束问题优化算法**：

* `method='CG'`: *非线性共轭梯度算法*，只能处理无约束优化问题，需要使用一阶导数函数。
* `method='BFGS'`: *拟 Newton 法*，只能处理无约束优化问题，需要使用一阶导数函数。BFGS 算法性能良好，是无约束优化问题的默认算法。
* `method='Newton-CG'`: *截断 Newton 法*，只能处理无约束优化问题，需要使用一阶导数函数，适合处理大规模问题。
* `method='dogleg'`: *Dog-leg 信赖域算法*，需要使用梯度和 Hessian 矩阵（必须正定），只能处理无约束优化问题。
* `method='trust-ncg'`: 采用 *Newton 共轭梯度信赖域算法*，需要使用梯度和 Hessian 矩阵（必须正定），只能处理无约束优化问题，适合大规模问题。
* `method='trust-exact'`: 求解*无约束极小化问题的信赖域方法*，需要梯度和 Hessian 矩阵（不需要正定）。
* `method='trust-krylov'`: 使用 *Newton-GLTR 信赖域算法*，需要使用梯度和 Hessian 矩阵（必须正定），只能处理无约束优化问题，适合中大规模问题。

**对于边界约束条件问题优化算法**：

* `method='Nelder-Mead'`: *下山单纯形法*，可以处理边界约束条件（决策变量的上下限），只使用目标函数，不使用导数函数或二阶导数，具有较强的鲁棒性。
* `method='L-BFGS-B'`: *改进的 BFGS 拟Newton 法*，"L" 指有限内存，"B" 指边界约束，可以处理边界约束条件，需要使用一阶导数函数。L-BFGS-B 算法性能良好，内存消耗小，适合处理大规模问题，是边界约束优化问题的默认算法。
* `method='Powell'`: *改进的共轭方向法*，可以处理边界约束条件（决策变量的上下限）。
* `method='TNC'`: *截断Newton 法*，可以处理边界约束条件。

**对于带有约束条件问题优化算法**：

* `method='COBYLA'`: *线性近似约束优化方法*，通过线性逼近目标函数和约束条件来处理非线性问题。只使用目标函数，不需要导数或二阶导数值，可以处理约束条件。
* `method='SLSQP'`: *序贯最小二乘规划算法*，可以处理边界约束、等式约束和不等式约束条件。SLSQP 算法性能良好，是带有约束条件优化问题的默认算法。
* `method='trust-constr'`: *信赖域算法*，通用的约束最优化方法，适合处理大规模问题。


```python
from scipy.optimize import brent, fmin, fmin_ncg, minimize
import numpy as np

# 1. Demo1：单变量无约束优化问题(Scipy.optimize.brent)

def objf(x):  # 目标函数
    fx = x**2 - 8*np.sin(2*x+np.pi)
    return fx
xIni = -5.0
xOpt= brent(objf, brack=(xIni,2))
print("xIni={:.4f}\tfxIni={:.4f}".format(xIni,objf(xIni)))
print("xOpt={:.4f}\tfxOpt={:.4f}".format(xOpt,objf(xOpt)))

def objf2(x):  # Rosenbrock benchmark function
    fx = 100.0 * (x[0] - x[1] ** 2.0) ** 2.0 + (1 - x[1]) ** 2.0
    return fx

xIni = np.array([-2, -2])
xOpt = fmin(objf2, xIni)
print("xIni={:.4f},{:.4f}\tfxIni={:.4f}".format(xIni[0],xIni[1],objf2(xIni)))
print("xOpt={:.4f},{:.4f}\tfxOpt={:.4f}".format(xOpt[0],xOpt[1],objf2(xOpt)))
```
在教材代码上添加显示图形部分。
```python

import numpy as np
from scipy.optimize import brent, fmin
import matplotlib.pyplot as plt

# 1. Demo1：单变量无约束优化问题(Scipy.optimize.brent)
def objf(x):  # 目标函数
    fx = x**2 - 8*np.sin(2*x+np.pi)
    return fx

xIni = -5.0
xOpt = brent(objf, brack=(xIni, 2))
print("xIni={:.4f}\tfxIni={:.4f}".format(xIni, objf(xIni)))
print("xOpt={:.4f}\tfxOpt={:.4f}".format(xOpt, objf(xOpt)))

# 绘制目标函数图像
x_values = np.linspace(-5, 2, 400)
y_values = objf(x_values)
plt.figure(figsize=(8, 6))
plt.plot(x_values, y_values, label='Objective Function')
plt.scatter(xIni, objf(xIni), color='red', zorder=5, label='Initial Guess')
plt.scatter(xOpt, objf(xOpt), color='green', zorder=5, label='Optimized Point')
plt.xlabel('x')
plt.ylabel('f(x)')
plt.legend()
plt.title('Optimization with brent')
plt.grid(True)

# 2. Demo2：多变量无约束优化问题(Scipy.optimize.fmin)
def objf2(x):  # Rosenbrock benchmark function
    fx = 100.0 * (x[0] - x[1] ** 2.0) ** 2.0 + (1 - x[1]) ** 2.0
    return fx

xIni = np.array([-2, -2])
xOpt = fmin(objf2, xIni)
print("xIni={:.4f},{:.4f}\tfxIni={:.4f}".format(xIni[0], xIni[1], objf2(xIni)))
print("xOpt={:.4f},{:.4f}\tfxOpt={:.4f}".format(xOpt[0], xOpt[1], objf2(xOpt)))

# 绘制Rosenbrock函数图像
x = np.linspace(-3, 3, 400)
y = np.linspace(-2, 4, 400)
X, Y = np.meshgrid(x, y)
Z = 100.0 * (X - Y ** 2.0) ** 2.0 + (1 - Y) ** 2.0

plt.figure(figsize=(8, 6))
plt.contour(X, Y, Z, levels=np.logspace(-1, 3, 100), norm=plt.Normalize(vmin=Z.min(), vmax=Z.max()), cmap='viridis')
plt.scatter(xIni[0], xIni[1], color='red', zorder=5, label='Initial Guess')
plt.scatter(xOpt[0], xOpt[1], color='green', zorder=5, label='Optimized Point')
plt.xlabel('x[0]')
plt.ylabel('x[1]')
plt.legend()
plt.title('Optimization with fmin')
plt.grid(True)

# 显示所有绘图
plt.show()

```
教材代码
```python

#目标函数：
def func(args):
    fun = lambda x: 60 - 10*x[0] - 4*x[1] + x[0]**2 + x[1]**2 - x[0]*x[1] 
    return fun

#约束条件，包括等式约束和不等式约束
def con(args):
    cons = ({'type': 'eq', 'fun': lambda x: x[0]+x[1]-8})
    return cons
# 解决问题是：当x_1+x_2=8时，求解函数60-10x_1-4x_2+x_1^2+x_2^2-x_1x_2的极小值
if __name__ == "__main__":
    args = ()
    args1 = ()
    cons = con(args1)
    x_0 = np.array((2.0, 1.0)) #设置初始值，初始值的设置很重要，很容易收敛到另外的极值点中，建议多试几个值
    #求解#
    res = minimize(func(args), x_0, method='SLSQP', constraints=cons)
    print(res)



def objF4(x):  # 定义目标函数
    a, b, c, d = 1, 2, 3, 8
    fx = a*x[0]**2 + b*x[1]**2 + c*x[2]**2 + d
    return fx

# 定义约束条件函数
def constraint1(x):  # 不等式约束 f(x)>=0
    return x[0]** 2 - x[1] + x[2]**2
def constraint2(x):  # 不等式约束 转换为标准形式
    return -(x[0] + x[1]**2 + x[2]**3 - 20)
def constraint3(x):  # 等式约束
    return -x[0] - x[1]**2 + 2
def constraint4(x):  # 等式约束
    return x[1] + 2*x[2]**2 -3
# 定义边界约束
b = (0.0, None)
bnds = (b, b, b)
# 定义约束条件
con1 = {'type': 'ineq', 'fun': constraint1}
con2 = {'type': 'ineq', 'fun': constraint2}
con3 = {'type': 'eq', 'fun': constraint3}
con4 = {'type': 'eq', 'fun': constraint4}
cons = ([con1, con2, con3,con4])  # 3个约束条件
# 求解优化问题
x_0 = np.array([1., 2., 3.])  # 定义搜索的初值
res = minimize(objF4, x_0, method='SLSQP', bounds=bnds, constraints=cons)
print("Optimization problem (res):\t{}".format(res.message))  # 优化是否成功
print("xOpt = {}".format(res.x))  # 自变量的优化值
print("min f(x) = {:.4f}".format(res.fun))  # 目标函数的优化值
def objF5(x,args):  # 定义目标函数
    a,b,c,d = args
    fx = lambda x: a*x[0]**2 + b*x[1]**2 + c*x[2]**2 + d
    return a*x[0]**2 + b*x[1]**2 + c*x[2]**2 + d

def constraint1():  # 定义约束条件函数
    cons = ({'type': 'ineq', 'fun': lambda x: (x[0]**2 - x[1] + x[2]**2)},  # 不等式约束 f(x)>=0
            {'type': 'ineq', 'fun': lambda x: -(x[0] + x[1]**2 + x[2]**3 - 20)},  # 不等式约束 转换为标准形式
            {'type': 'eq', 'fun': lambda x: (-x[0] - x[1]**2 + 2)},  # 等式约束
            {'type': 'eq', 'fun': lambda x: (x[1] + 2*x[2]**2 - 3)})  # 等式约束
    return cons

# 定义边界约束
b = (0.0, None)
bnds = (b, b, b)
# 定义约束条件
cons = constraint1()
args1 = (1,2,3,8)  # 定义目标函数中的参数
# 求解优化问题
x_0 = np.array([1., 2., 3.])  # 定义搜索的初值
res1 = minimize(objF5, x_0=x_0, args=[1,2,3,8], method='SLSQP', bounds=bnds, constraints=cons)
print("Optimization problem (res1):\t{}".format(res1.message))  # 优化是否成功
print("xOpt = {}".format(res1.x))  # 自变量的优化值
print("min f(x) = {:.4f}".format(res1.fun))  # 目标函数的优化值
```

代码中求解优化问题代码
res1 = minimize(objF5, x_0=x_0, args=[1,2,3,8], method='SLSQP', bounds=bnds, constraints=cons)
需要改为res1 = minimize(objF5, x_0, args=[1,2,3,8], method='SLSQP', bounds=bnds, constraints=cons)

修改后并添加输出图形
```python
import numpy as np
from scipy.optimize import minimize
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D

# 定义目标函数
def objF5(args):  
    a, b, c, d = args
    fun = lambda x: a*x[0]**2 + b*x[1]**2 + c*x[2]**2 + d
    return fun

# 定义约束条件函数
def constraint1():  
    cons = ({'type': 'ineq', 'fun': lambda x: (x[0]**2 - x[1] + x[2]**2)},  
            {'type': 'ineq', 'fun': lambda x: -(x[0] + x[1]**2 + x[2]**3 - 20)},  
            {'type': 'eq', 'fun': lambda x: (-x[0] - x[1]**2 + 2)},  
            {'type': 'eq', 'fun': lambda x: (x[1] + 2*x[2]**2 - 3)})  
    return cons

# 定义边界约束
b = (0.0, None)
bnds = (b, b, b)

# 定义约束条件
cons = constraint1()
args1 = (1, 2, 3, 8)  # 定义目标函数中的参数

# 求解优化问题
x_0 = np.array([1., 2., 3.])  # 定义搜索的初值
res1 = minimize(objF5(args1), x_0, method='SLSQP', bounds=bnds, constraints=cons)
print("Optimization problem (res1):\t{}".format(res1.message))  # 优化是否成功
print("xOpt = {}".format(res1.x))  # 自变量的优化值
print("min f(x) = {:.4f}".format(res1.fun))  # 目标函数的优化值

# 绘制目标函数图像
x = np.linspace(-10, 10, 400)
y = np.linspace(-10, 10, 400)
X, Y = np.meshgrid(x, y)
Z = 1*X**2 + 2*Y**2  # 这里我们只绘制了目标函数的一部分，因为完整的函数需要三维空间

fig = plt.figure(figsize=(10, 8))
ax = fig.add_subplot(111, projection='3d')
ax.plot_surface(X, Y, Z, rstride=10, cstride=10, alpha=0.3, color='blue', edgecolor='black')
ax.scatter(x_0[0], x_0[1], objF5(args1)(x_0), color='red', zorder=5, label='Initial Guess')
ax.scatter(res1.x[0], res1.x[1], res1.fun, color='green', zorder=5, label='Optimized Point')
ax.set_xlabel('x[0]')
ax.set_ylabel('x[1]')
ax.set_zlabel('f(x)')
ax.legend()
plt.title('Optimization with minimize')
plt.show()

```


### 3.8.2  使用cvxpy求解函数优化问题

CVXPY 是一种用于凸优化问题的 Python 嵌入式建模语言。它允许您以遵循数学的自然方式表达您的问题，而不是求解器要求的限制性标准形式

| 求解状态                  | 含义  |
| --------------------- | --- |
| OPTIMAL               | 最优解 |
| INFEASIBLE            | 不可行 |
| UNBOUNDED             | 无界  |
| OPTIMAL_INACCURATE    | 不精确 |
| INFEASIBLE_INACCURATE | 不精确 |
| UNBOUNDED_INACCURATE  | 不精确 |

**CVXPY 的变量类型**

变量可以是标量、向量以及矩阵 cvxpy 中可以做常数使用的有：
- NumPy `ndarray`s
- NumPy `matrice`s
- SciPy sparse matrices

CVXPY 的约束可以使用 `==`, `<=`，`>=` ，不能使用`<` ，`>`。也不能使用`0 <= x <= 1` or `x == y == 2`。
`parameters`可以理解为参数求解问题里的一个常数，可以是标量、向量、矩阵。在没有求解问题前（调用类`xxx.solve()`），其允许你改变其值。

**例1**

$$
\begin{align}
\text{Maximize} \quad & 72x_1 + 64x_2 && \\
\quad & \\
& x_1 + x_2 \leq 50 && \\
& 12x_1 + 8x_2 \leq 480 && \\
& 3x_1 \leq 100 && \\
& x_1 \geq 0 && \\
& x_2 \geq 0 && \\
\end{align}
$$


```python
import cvxpy as cp
import numpy as np

coef = np.array([72, 64])#输入目标函数系数
left = np.array([[1, 1], [12, 8], [3, 0]])#输入约束条件系数
right = np.array([50, 480, 100])#输入约束条件上限值
x = cp.Variable(2)#构造决策变量
obj = cp.Maximize(coef @ x)#构造目标函数
cons = [x >= 0, left @ x <= right]#构造约束条件
prob = cp.Problem(obj, cons)#构建模型
prob.solve(solver='GUROBI')#模型求解
print("最优值:", prob.value)
print("最优解:", x.value)
print("剩余牛奶：", right[0] - sum(left[0] * x.value))
print("剩余劳动时间：", right[1] - sum(left[1] * x.value))
print("A1剩余加工能力：", right[2] - sum(left[2] * x.value))
```

教材代码执行后显示 SolverError: The solver GUROBI is not installed.
原因是本地环境中没有安装 `GUROBI` 求解器。`GUROBI` 是一个商业的优化求解器。

该用SCS求解器
```python
import cvxpy as cp
import numpy as np

coef = np.array([72, 64])#输入目标函数系数
left = np.array([[1, 1], [12, 8], [3, 0]])#输入约束条件系数
right = np.array([50, 480, 100])#输入约束条件上限值
x = cp.Variable(2)#构造决策变量
obj = cp.Maximize(coef @ x)#构造目标函数
cons = [x >= 0, left @ x <= right]#构造约束条件
prob = cp.Problem(obj, cons)#构建模型
prob.solve(solver='SCS')#模型求解
print("最优值:", prob.value)
print("最优解:", x.value)
print("剩余牛奶：", right[0] - sum(left[0] * x.value))
print("剩余劳动时间：", right[1] - sum(left[1] * x.value))
print("A1剩余加工能力：", right[2] - sum(left[2] * x.value))
```

执行结果
```python
最优值: 3359.999217288345
最优解: [20.00010741 29.99986693]
剩余牛奶： 2.5656508910287812e-05
剩余劳动时间： -0.00022440038628701586
A1剩余加工能力： 39.999677760656866
```


该用ECOS求解器
```python
import cvxpy as cp
import numpy as np

coef = np.array([72, 64])#输入目标函数系数
left = np.array([[1, 1], [12, 8], [3, 0]])#输入约束条件系数
right = np.array([50, 480, 100])#输入约束条件上限值
x = cp.Variable(2)#构造决策变量
obj = cp.Maximize(coef @ x)#构造目标函数
cons = [x >= 0, left @ x <= right]#构造约束条件
prob = cp.Problem(obj, cons)#构建模型
prob.solve(solver='ECOS')#模型求解
print("最优值:", prob.value)
print("最优解:", x.value)
print("剩余牛奶：", right[0] - sum(left[0] * x.value))
print("剩余劳动时间：", right[1] - sum(left[1] * x.value))
print("A1剩余加工能力：", right[2] - sum(left[2] * x.value))
```

执行结果
```python
最优值: 3359.999999817631
最优解: [19.99999998 30.00000002]
剩余牛奶： 7.513705213568755e-10
剩余劳动时间： 7.315156835829839e-08
A1剩余加工能力： 40.00000005035543
```

两个求解器的结果并无一致。

## 3.9  动态规划与贪心算法


动态规划和递归问题是算法研究中一项非常经典的话题。

### 3.9.1  递归与动态规划


斐波那契 (Fibonacci) 数列，形式是$1,1,2,3,5,8,\dots$。斐波那契数列的算法是从第三项往后，每一项等于前两项之和。数学上的递推公式是：
$$
F_{n} = F_{n-1} + F_{n-2}, n \geqslant 3. \tag{3.9.1}
$$
而斐波那契数列的前两项为$1$。如果我们把这个公式翻译为python代码，
```python
def fibonacci(n):
    if n == 1 or n == 2:
        return 1
    else:
        return fibonacci(n-1) + fibonacci(n-2)
```

一种可行的办法就是把重复计算的东西存到一张表格里面，到时候如果需要计算我可以不用从头开始递归而是采取查表的方法开箱即用。当然，这样子减少重复计算时间开销的代价就是存储这张中间表需要一定的存量，也就是空间开销。这种以空间换时间的方式就是动态规划。而在动态规划当中，最主要的就是上面的递归方程。当然，如果像图这样把问题的递归状态空间树画出来是一种很好的理解方式，但是在画状态空间树的时候其实你会发现搜索过程中对于某些问题有些节点（也就是解）是不合理的，是可以采取剪枝的策略的。这就是一种优化方法。

动态规划没有解题范式，但宏观上有一个通用方法论：

* 问题分解为若干个子问题
* 找状态，选择合适的状态$S(k)$，需要描述多种可能结果的演变
* 做决策，确定决策变量以及可行的动作
* 确定状态转移方程$S(k+1)$=$f(S(k))$
* 确定目标$V(k,n)$，即最终需要达到的目标
* 寻找目标的终止条件

**最核心的步骤是找到状态转移方程/递推方程**

### 3.9.2  背包问题的求解

上一节的最后给的一个背包问题的案例其实就可以用动态规划去做它，由于物品只能是拿与不拿，不能拿一部分，所以又叫0-1背包问题。0-1背包问题在python当中没有内置的函数去调用，所以如果用python写动态规划结构只能自己写因为情况很多很灵活。

以上一节的最后给出的一个背包问题为例，首先我们为了记录方便可以建立一个数组存储每一次操作的背包容量和商品的利润。开始状况下我们的背包容量有$20$，在检索每一个物品的过程中我们会对比物品的体积和包的容量情况，如果体积比现有剩余容量大，我们会考虑需不需要从包中取出某样物品后放入这样物品；如果现有剩余容量还可以装得下它，那么我们也会考虑装下它的最优利润和不装它的最优利润。因为每一次装载会引起容量变化，当容量不再是$20$，物品被排除一样以后最优利润的求解难度也就不一样了；如果子问题能够在我们建立的备忘录数组中检索到，那么这个问题也就可解了。

```python
import numpy as np
m = 5  # 投资总额
n = 6
k = 4  # 项目数

# m元钱，n项投资 k个项目

dp = np.zeros((m, n))  # dp[i][j]  从1-i号项目中选择，投资j万元，所取得的最大收益
mark = np.zeros((m, n))  # 从1-i号项目中选择，投资j万元，获得最大收益时，在第i号项目中投资了多少钱
f = np.array([[0, 0, 0, 0, 0, 0],
              [0, 11, 12, 13, 14, 15],
              [0, 0, 5, 10, 15, 20],
              [0, 2, 10, 30, 32, 40],
              [0, 20, 21, 22, 23, 24]])

# 初始化第一行

for j in range(m + 1):
    dp[1][j] = f[1][j]
    mark[1][j] = j
for i in range(1, k + 1):
    for j in range(1, m + 1):
        for k in range(j):
            if dp[i][j] < f[i][k] + dp[i - 1][j - k]:
                dp[i][j] = f[i][k] + dp[i - 1][j - k]  # 更新当前最优解
                mark[i][j] = k  # 更新标记函数

print("最大收益", dp[4][5])
for i in range(1, k + 1):
    for j in range(m + 1):
        print("(%d, %d)" % (dp[i][j], mark[i][j]), end="\t")
    print("\n")
for i in range(k, 0, -1):
    print(f"第{i}个项目投资{mark[i][m]}元")
    m = m - int(mark[i][m])
```

### 3.9.3  贪心策略

贪心策略：不会考虑容量问题和全局最优，他只想着怎么把当前的最优选择拿到。他第一步会选择货物1因为它最贵重，这个时候你只剩下了12吨；第二步看到第二贵重的6号货物，这时他只剩下6吨空余；第三步他看到第三贵重的4号货物并装上车，结果只剩下了1吨什么也装不了。但显然，这并不是使利益最大化的方案。

贪心策略在某些问题中往往是有效的，因为它坚信“只要我每一步的选择都是最好的，我最后的结果一定是最好的”。而动态规划是一种全局思想，它认为“我暂时可以不要那么好的选择，退而求其次，但我能保证最后的结果最好”。

二者最大的共同之处就在于：它们的思想都是通过每一步选择一件物品来把原始问题划分为子问题，都有子问题结构和可分性。而且它们的最终目标都是使得最后的总价值是最优的。但究竟什么问题适合贪心，什么问题适合动态规划，尚需要读者见招拆招。

## 3.10  博弈论与排队论初步

### 3.10.1博弈论

博弈可分为合作与非合作两种，其核心差异在于决策者间的相互作用是否能导致一项具有约束力的协议。若有，则为合作博弈；若无，则为非合作博弈。
在合作博弈中，关键问题是如何分享合作带来的成果；而在非合作博弈中，每个决策者都需考虑如何选择自身行动，即决策变量的取值。更广泛地说，每个决策者必须制定自身的行动策略，决定在何种情况下采取何种行动。根据决策者行动是否同时进行或按顺序进行，非合作博弈可分为静态与动态。
此外，根据决策者在决策时所掌握的信息量不同，非合作博弈可分为完全信息与不完全信息博弈。博弈的要素包括参与者、决策者、策略空间、决策变量的取值范围、效用函数以及决策的目标函数。

**例3.9** 点球大战
在点球大战中，我们假设踢球方和守门方都有相同的进球概率，用p表示。因此，守门方的失分概率也是$p$，这形成了一个*零和博弈*。在这种情况下，踢球方得分的概率也是$p$，与守门方失分概率相等。

|      | 扑向左边 | 扑向右边 |
| ---- | ---- | ---- |
| 踢到左边 | 0.58 | 0.95 |
| 踢到右边 | 0.93 | 0.70 |
**Nash 均衡**：单向改变战略并不能提高自己效用，即每一方的策略对对方而言都是最优的点球大战的进球概率。
$$
\begin{align}
S_{1} &= \left\{  p=(p_{1}, p_{2}): 0 \leqslant p_{i} \leqslant 1, \sum\limits_{i=1}^{2}  p_{i} = 1  \right\} \tag{3.10.1}\\
S_{2} &= \left\{  q=(q_{}{1}, q_{2}): 0 \leqslant q_{i} \leqslant 1, \sum\limits_{i=1}^{2}  q_{i} = 1  \right\} \tag{3.10.2}\\
\end{align}
$$
对于守门员来说，他希望平均的进球概率尽可能小，但攻球人的目标相反：
$$
\max_{p} \min_{q} p^{\top}Mq, \tag{3.10.3}
$$
对函数进行进一步优化：
$$
\begin{align}
y &= \max_{p} \min_{q} p^{\top}Mq\\
&= (0.23 - 0.6p)q + (0.25p + 0.7)\\
&= (0.25 - 0.6q)p + (0.23q + 0.7)\\
\end{align} \tag{3.10.4}
$$

<table>
  <thead>
    <tr>
      <th ROWSPAN="2">击球手</th>
      <th COLSPAN="2">接球手</th>
    </tr>
    <tr>
      <th>快球</th>
      <th>弧线球</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td>快球</td>
      <td>0.4（击球手得分）</td>
      <td>0.2（击球手得分）</td>
    </tr>
    <tr>
      <td>弧线球</td>
      <td>0.2（击球手得分）</td>
      <td>0.3（击球手得分）</td>
    </tr>
  </tbody>
</table>

击球手为了使击球平均分最大，面临什么样的约束呢？投球手可以全部投出快球或者弧线球，也就是说，投球手可以采用它的两个纯策略之一来应对击球手的混合策略，这两个纯策略给击球手最大化击球平均分能力施加了一个上限。
此时原问题可以退化为一个线性规划问题：
$$
\begin{align}
\text{maximize}~& A \\[0.5em]
\text{s.t.}~
& A < 0.4p_{1} + 0.1(1-p_{1})\\
& A < 0.2p_{1} + 0.3(1-p_{1})
\end{align} \tag{3.10.5}
$$
其中
* $A$：击球平均分 
* $p$：击球手猜中快球的比例 
* $1-p$：击球手猜中弧线球的比例。

投球手为了使击球平均分最小，面临什么样的约束？击球手可以全部猜测快球或者弧线球。也就是击球手可以采用两个纯策略之一应对投球手的混合策略，这两个纯策略给投球手最小化击球平均分的能力施加了一个下限。
$$
\begin{align}
\text{minimize}~& A \\[0.5em]
\text{s.t.}~
& A > 0.4p_{1} + 0.2(1-p_{1})\\
& A > 0.1p_{1} + 0.3(1-p_{1})
\end{align} \tag{3.10.6}
$$
其中
* $q$：投球手投出快球的比例
* $1-q$：投球手投出弧线球的比例

**例3.10** 企业经营策略博弈
企业的经营活动可以被视作一种博弈，其目标是找到一种策略，无论经济环境如何变化，都能够保障企业获得稳定的经营结果。
<table>
  <thead>
    <tr>
      <th ROWSPAN="2">企业</th>
      <th COLSPAN="2">经济</th>
    </tr>
    <tr>
      <th>差</th>
      <th>好</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td>小</td>
      <td>500</td>
      <td>300</td>
    </tr>
    <tr>
      <td>大</td>
      <td>100</td>
      <td>900</td>
    </tr>
  </tbody>
</table>
在这个模型中，$V$ 代表企业的净利润，$x$ 表示企业采用小规模生产策略的比例，$(1-x)$ 则代表企业采用大规模生产策略的比例。
当经济环境较为不利时，企业的利润满足 $V<500x+100(1-x)$；而当经济环境较为有利时，企业的利润满足 $V<300x+900(1-x)$。
因此，我们可以将这一问题总结为以下的线性规划优化问题：
$$
\begin{align}
\text{maximize}~& V \\[0.5em]
\text{s.t.}~
& V<500x+100(1-x)\\
& V<300x+900(1-x)\\
& 0<x<1
\end{align} \tag{3.10.7}
$$

通过线性规划方法，我们发现当$x=0.8$时取得了最优解。这意味着企业应该在$80\%$的时间内采用小规模生产策略，在$20\%$的时间内采用大规模生产策略，这是一种相对保守的经营策略。

**例3.11** 经济的博弈

经济的运行也可以被视为一种博弈，其目标是预测经济可能采取的最不利情形。
在这一模型中，$V$代表企业的净利润，$y$表示经济采用差策略的比例，$(1-y)$则表示经济采用好策略的比例。有$V>500y+300(1-y)$企业采用纯小规模生产的策略；
当经济采用差策略时，企业的利润满足$V>500y+300(1-y)$；而当经济采用好策略时，企业的利润满足 $V>100y+900(1-y)$。
因此，我们可以将这一问题总结为以下的线性规划优化问题：
$$
\begin{align}
\text{maximize}~& V \\[0.5em]
\text{s.t.}~
& V>500y+300(1-y)\\
& V>100y+900(1-y)\\
& 0<y<1
\end{align} \tag{3.10.8}
$$

通过线性规划方法，我们发现当$y=0.6$时取得了最优解。这意味着经济中60%的策略是不利的，而40%的概率是有利的。

在部分冲突博弈中，参与者的目标是什么？在完全冲突的情形中，每个参与者希望最大化 ta 的支付，在这个过程中同时最小化另一个参与者的支付。但是在部分冲突博弈中，一个参与者可能会有以下目标中的任意一个目标：

1. *最大化 ta 的支付*： 每个参与者选择一个策略，希望最大化他的支付。当一个参与者推理另一个参与者应该如何应对时，这个参与者不会把保证另一个参与者得到“公平的”结果作为目标，参与者最大化他自己的支付。
2. *找到一个稳定的结果*： 参与者通常会有兴趣找到一个稳定的结果，纳什均衡结果是任何一个参与者都不能单方面得到进一步改善的结果，因此代表了一种稳定的结果。
3. *最小化对手支付*： 假设有两家公司，其产品市场相互作用，但不是完全冲突的，每家公司可能从最大化自身支付开始，但如果对结果不满意，这两家公式可能会变成敌对，并选择最小化另一支付的目标，也就是说一个参与者可能会放弃它最大化自己利润的长期目标，并选择最小化对手利润的短期目标。
4. *找到一个共同公平的结果*，这可能是在仲裁人的帮助下得到的： 两个参与者可能都对当前的状况不满意，相互最小化对方所得到的结果可能对双方都是很差的，在这种情况下，参与者可能会同意接受仲裁者的决策，而仲裁者必须确定一个公平的解。
5. 
**演化博弈**

不同于传统的经典博弈论，演化博弈理论是把博弈理论分析和动态演化过程分析结合起来的一种理论，其强调的是一种动态理论。Maynard Smith和Price将生物进化理论引入到博弈论提出演化博弈论，在演化博弈论中的纳什均衡是参与方根据各自所面对的环境不断调整决策最终实现均衡的动态过程。

在传统博弈理论中，常常假定参与人是*完全理性*的，且参与人在完全信息条件下进行的，但在现实的经济生活中的参与人来讲，参与人的完全理性与完全信息的条件是很难实现的。在企业的合作竞争中，参与人之间是有差别的，经济环境与博弈问题本身的复杂性所导致的信息不完全和参与人的有限理性问题是显而易见的。

完全理性对博弈主体的理性要求十分严格，因为理性程度高可以使得博弈数学分析更加方便可靠。然而实际生活中的决策环境十分复杂，信息存在着不对称等现象，博弈方很难掌握所有的信息并进行完全理性的思考，因此有限理性才是比较实际的做法。很显然有限理性博弈需要考虑的因素更多，它比完全理性博弈更加复杂，而演化博弈就是一种有限理性的博弈方法，复制动态和演化稳定策略则是演化博弈的核心。

### 3.10.2 排队论


排队论，又称随机服务系统理论，是应用数学的一个分支，专门研究和解决拥挤现象问题。其研究内容主要涵盖以下三个方面：

1. 性态问题：主要研究各种排队系统的概率规律性，包括队列长度分布、顾客等待时间分布以及系统忙期分布等。性态问题包括瞬态和稳态两种情形。
2. 最优化问题：包括静态最优和动态最优。静态最优指的是最佳系统设计，即如何设计排队系统以最大化效率或最小化成本。而动态最优则涉及最佳运营策略，即在实际运行中如何调整服务机制以优化系统性能。
3. 统计推断问题：主要用于判断排队系统的类型，以便进行进一步分析和优化。

在排队系统中，顾客从顾客源（总体）出发，到达服务机构（服务台、服务员）前排队等候接受服务，服务完成后再离开。排队结构指的

一个排队系统包括：

1. 在一定时间内顾客平均到达多少？
2. 按什么规律到达（输入过程服从什么分布）？
3. 进入系统的顾客按照什么规则排队？
4. 服务机构设置多少服务设施？排列形式？
5. 服务时间服从什么分布？

表1：表示相继到达间隔时间和服务时间的各种分布的符号
	符号	含义



输入
顾客到达分布


输出
服务时间分布	M
(Markov)	负指数分布
Negative Exponential
	D	确定型Deterministic
	GI	一般相互独立分布
General Independent
	Ek	K阶爱尔朗分布
Erlang distribution
	G	一般服务时间分布
General 
服务规则	FCFS	先到先服务
	LCFS	后到先服务
	PR	带优先权服务
	SIRO	随机服务


排队系统的要素：

* $X$: 相继到达的间隔时间的分布，一般为负指数分布
* $Y$: 服务时间的分布，一般为负指数分布或者确定性
* $Z$: 服务台的数目，1台或者多台
* $A$: 系统客量的限制，系统中是否存在顾客的最大数量限制
* $B$: 顾客源数目，顾客源是否有限
* $C$: 服务规则，先到先服务或者后到先服务等

| 数量指标 | 符号  | 含义  |
| ---- | --- | --- |
|队长	|$L_s$	|系统中的平均顾客数|
|等待队长的数量|	$L_q$	|系统中处于等待的顾客的数量|
|平均逗留时间	|$W$|	顾客进入系统到离开系统的这段时间|
|平均等待时间|	$W_a$|	顾客进入系统到接受服务的这段时间|
|平均到达率	|$\lambda$	|单位时间内平均到达的顾客数|
|平均服务率|	$\mu$	|单位时间内受到服务的顾客平均数|
|单个服务台的服务强度|	$p$	|每个服务台在单位时间内的服务强度|
|平均负荷	|$\rho$	|单个服务台在单位时间内的平均负荷|

智能仓库中配置多个搬运机器人，中心控制系统接收到订单后，经过分析拆解为相应的拣选任务，然后根据任务优先级，通过一定的分配算法，将任务分配给当前处于空闲状态的搬运机器人。这里，我们将订单看作顾客，搬运机器人看作服务台，不考虑系统对订单的处理及任务分配过程。那么，整个系统可以抽象为一个多服务台排队系统（M/M/C）。

对于仓库机器人数量分析问题，若只考虑订单到达和机器人搬运的过程，那么可以将该问题简化为排队论中的多服务台排队系统（M/M/N），前两个M表示顾客到达时间间隔和机器人服务时间均服从负值数分布，C表示为多个服务台，所以M/M/1即表示单服务台系统。基本的思路是：将拣选机器人看作服务台，因为仓库中是由多个搬运机器人组成的多机器人系统，所以是多个服务台；此外，假设顾客（即订单）到达时间间隔和机器人服务时间都服从负值数分布。通过以上简化，即可将仓库机器人数量需求分析问题简化为M/M/C问题。

排队论中有几个重要的指标：系统服务强度$\rho$，系统空闲概率$p_{0}$，系统平均排队等待的订单数$L_q$，系统中平均订单数（包括排队等待和正在接受服务的订单）$L_s$，系统中订单的平均等待时间$W_q$，系统中订单的平均逗留时间（包括等待时间和接受服务时间）$W_s$，上面几个指标的计算公式如下：
$$
\begin{align}
\rho &= \frac{\lambda}{C\mu}, \tag{3.10.16}\\
p_{0} &= \left[ \sum\limits_{k=1}^{C-1} \frac{1}{k!}\left( \frac{\lambda}{\mu} \right) + \frac{1}{C!(1-\rho)}\left( \frac{\lambda}{\mu} \right)^{C} \right]^{-1}, \tag{3.10.17}\\
L_{q} &= \frac{(C\rho)^{C}\rho}{C!(1-\rho)^{2}}\cdot p_{0}, \tag{3.10.18}\\
L_{s} &= L_{q} + \frac{\lambda}{\mu}, \tag{3.10.19}\\
W_{q} &= \frac{L_{q}}{\lambda}, \tag{3.10.20}\\
W_{s} &= \frac{L_{s}}{\lambda}. \tag{3.10.21}
\end{align} 
$$


输入$300$，$12$，$20$，即达到率为$300$个/小时，服务率为$12$个/小时，机器人数量为$30$，执行代码后可得到结果：

```python
def factorials(x):
    '''
    利用递归的阶乘计算函数
    :return:
    '''
    if  x ==   0  or    x   == 1:
        return  1
    else:
        return  x *    factorials(x    -   1)

class   QueuingTheory(object):
    def __init__(self,   ar,    sr, snum):
        '''
        排队论模型初始化
        :param  ar:顾客到达率
        :param  sr:机构服务率
        :param  snum:服务台数量
        '''
        self.ar =    ar
        self.sr =    sr
        self.snum   =  snum
        self.ro =    self.ar /    self.sr
        self.ros    =   self.ar    /   (self.sr   *  self.snum)
        self.p0 =    self.P0_Compute()   #系统中所有机器人空闲的概率
        self.cw =    self.CW_Compute()   #系统中订单排队的概率
        self.lq =    self.Lq_Compute()   #系统中排队等待的平均订单数
        self.ls =    self.lq +    self.ro #系统中的平均订单数
        self.rw =    (self.snum  - self.ls) /    self.snum   #系统中单个机器人的平均空闲率
        self.ws =    self.ls /    self.ar #系统中订单的平均等待时间
        self.wq =    self.lq /    self.ar #系统中订单的平均排队时间

    def P0_Compute(self):
        '''
        系统中所有机器人空闲的概率
        :return:
        '''
        result  = 0
        ro, ros = self.ar / self.sr, self.ar / (self.sr * self.snum)
        for k in range(self.snum):
            result += ro  ** k / factorials(k)
            result += ro  ** self.snum / factorials(self.snum) / (1 - ros)
        return  1/result  if    (1/result)>0    else    0

    def CW_Compute(self):
        '''
        订单排队的概率
        :return:
        '''
        ro, ros = self.ar / self.sr, self.ar / (self.sr * self.snum)
        return  ro ** self.snum * self.p0 / factorials(self.snum) / (1 - ros)

    def Lq_Compute(self):
        '''
        排队等待的平均订单数
        :return:
        '''
        ros =    self.ar / (self.sr * self.snum)
        return  self.cw   *  ros   /  (1-   ros)
def main():
    ar, sr,  snum  = list(map(float,  input('请输入系统到达率，服务率和服务台数量').split(',')))
    snum    =   int(snum)
    myqueuing   =  QueuingTheory(ar, sr,  snum)
    print('系统中所有机器人空闲的概率为%6.3f'%  myqueuing.p0)
    print('系统中订单排队的概率为%6.3f' %    myqueuing.cw)
    print('系统中单个机器人的平均空闲率为%6.3f' %    myqueuing.rw)
    print('系统中排队等待的平均订单数为%6.3f'   %  myqueuing.lq)
    print('系统中的平均订单数为%6.3f'   %  myqueuing.ls)
    print('系统中订单的平均排队时间为%6.3f分钟' %    (myqueuing.wq   *  60))
    print('系统中订单的平均等待时间为%6.3f分钟' %    (myqueuing.ws   *  60))
    print('系统总成本为%6.3f元' %    (1000*snum  + myqueuing.lq*100))
if __name__ == '__main__':
    main()
```


结果表明系统中平均同时存在 25 个订单，包括正在接受服务的和排队等待服务的订单。每个订单平均等待 5 分钟才能开始接受服务。最终系统的总成本为20000元。

## 3.11  多目标规划

如何解决多目标规划

从非线性规划的标准形式出发，我们定义一个二目标规划（其实多目标的策略和二目标也是一样的）：
$$
\begin{align}
\text{minimize}~& f(x), g(x) \\[0.5em]
\text{s.t.}~
& Ax \leqslant b\\
& C(x) \leqslant 0\\
& A_{\text{eq}}x = b_{\text{eq}}\\
& C_{\text{eq}}(x) = 0\\
& l_{b} \leqslant x \leqslant u_{b}
\end{align} \tag{3.11.1}
$$
多目标规划最常见的思路就是去将多目标问题转化为单目标问题求解，那么就需要对二目标进行综合。要想把它们综合起来也很容易，我可以根据经验或者资料取一个合适的常数对其进行加权求和，像这样：
$$
\begin{align}
\text{minimize}~& f(x) + \lambda g(x) \\[0.5em]
\text{s.t.}~
& Ax \leqslant b\\
& C(x) \leqslant 0\\
& A_{\text{eq}}x = b_{\text{eq}}\\
& C_{\text{eq}}(x) = 0\\
& l_{b} \leqslant x \leqslant u_{b}
\end{align} \tag{3.11.2}
$$

通过这种手段把它变成一个单目标规划就好解决了。而常数的取值我们也可以测试不同的数值，在后续也可以探讨最优解与这个常数取值之间的关系（它往往被视作一种灵敏性分析）。

另一种常见的手段是取乘积或者取比值。比如如果我们想最小化风险R并最大化收益E，我们可以最大化这样一个目标函数：
$$\text{maximize}~ \frac{E(x)}{R(x)}, \tag{3.11.3}$$
后续章节也会看到这两种综合策略在投资选股问题中的不同。

另一种常见的方法叫*理想点法*，它基于这样一个事实：与最优解越近的点，其目标函数值往往也越接近最优值。所以在可行域内可以分别求两个目标的最优解，然后再在可行域内找点，让这个点到两个目标最优解的距离之和最小。可以看下面这个例子：

**例3.14** 某公司考虑试生产两种太阳能电池甲和乙。但生产这两种产品会引起空气污染，因此，有两个目标:极大化利润和极小化总的污染，已经每单位产品收益、污染排放量、机器能力(小时)装配能力(人时)和可用的原材料(单位)的限制如下表所示。假设市场需求无限制，两种产品的产量和至少为10，则该公司应如何安排一个生产周期的生产？
	单位甲产品	单位乙产品	资源限量
设备工时	0.5	0.25	8
工人工时	0.2	0.2	4
原材料	1	5	72
利润	2	3	
污染排放	1	2	
在这个场景中，我们有两个目标：极大化利润和极小化污染。我们需要在给定的资源限制下，确定两种太阳能电池甲和乙的产量，使得这两个目标得到满足。

设甲产品的产量为 xA 单位，设乙产品的产量为xB单位。
目标函数：
* 极大化总利润：maxP = 2xA + 3xB)
* 极小化总污染：min E = xA + xB)

约束条件：
* 机器能力限制：0.5xA+ 0.2xB≤ 8
* 工人工时限制：0.2xA + 4xxB ≤ 4
* 原材料限制： xA + 5xB≤72
* 产量限制： xA,xB≥ 10

```python
import numpy as np
import cvxpy as cp

c1 = np.array([-2, -3])
c2 = np.array([1, 2])
a = np.array([[0.5, 0.25], [0.2, 0.2], [1, 5], [-1, -1]])
b = np.array([8, 4, 72, -10])
x = cp.Variable(2, pos=True)

# 1.线性加权法求解
obj = cp.Minimize(0.5*(c1+c2)@x)
con = [a@x <= b]
prob = cp.Problem(obj, con)
prob.solve(solver='GUROBI')
print('\n======1.线性加权法======\n')
print('解法一理想解：', x.value)
print('利润：', -c1@x.value)
print('污染排放：', c2@x.value)

# 2.理想点法求解
obj1 = cp.Minimize(c1@x)
prob1 = cp.Problem(obj1, con)
prob1.solve(solver='GUROBI')
v1 = prob1.value  # 第一个目标函数的最优值
obj2 = cp.Minimize(c2@x)
prob2 = cp.Problem(obj2, con)
prob2.solve(solver='GUROBI')
v2 = prob2.value  # 第二个目标函数的最优值
print('\n======2.理想点法======\n')
print('两个目标函数的最优值分别为：', v1, v2)
obj3 = cp.Minimize((c1@x-v1)**2+(c2@x-v2)**2)
prob3 = cp.Problem(obj3, con)
prob3.solve(solver='GUROBI')  # GLPK_MI 解不了二次规划，只能用CVXOPT求解器
print('解法二的理想解：', x.value)
print('利润：', -c1@x.value)
print('污染排放：', c2@x.value)

# 3.序贯法求解
con.append(c1@x == v1)
prob4 = cp.Problem(obj2, con)
prob4.solve(solver='GUROBI')
x_3 = x.value  # 提出最优解的值
print('\n======3.序贯法======\n')
print('解法三的理想解：', x_3)
print('利润：', -c1@x_3)
print('污染排放：', c2@x_3)
```
用SCS求解器替代GUROBI，三个解法得到的结果并不一致。

```python

======1.线性加权法======

解法一理想解： [10.19592276  9.80407423]
利润： 49.804068206150596
污染排放： 29.804071218341004

======2.理想点法======

两个目标函数的最优值分别为： -52.99997704905179 10.000002653488133
解法二的理想解： [13.35989926  5.28005244]
利润： 42.55995583627179
污染排放： 23.92000413910351

======3.序贯法======

解法三的理想解： [ 6.9999889  12.99999976]
利润： 52.999977078773796
污染排放： 32.99998841821015

```

$$
\begin{align}
\text{Maximize} \quad f_1= \quad & -3x_1 + 2x_2 && \\
\text{Maximize} \quad f_2= \quad & 4x_1 + 3x_2 && \\
\quad & \\
& 2x_1 + 3x_2 \leq 18 && \\
& 2x_1 + 1x_2 \leq 10 && \\
& x_1 \geq 0 && \\
& x_2 \geq 0 &&
\end{align}
$$

```python

from scipy.optimize import linprog
import numpy as np
 
c = [-3, 4]  # 注意：c的顺序应与变量x的顺序对应，即c[0]对应x[0]，c[1]对应x[1]
 
A = np.array([[2, 3], [2, 1]])
b = np.array([18, 10])
 
x_0_bounds = (0, None)  # x_0的界限是[0, +∞)
x_1_bounds = (0, None)  # x_1的界限是[0, +∞)
 
res = linprog(c, A_ub=A, b_ub=b, bounds=[x_0_bounds, x_1_bounds], method='highs')
 
if res.success:
    print("找到最优解:")
    print("x_0 =", res.x[0])
    print("x_1 =", res.x[1])
    print("目标函数值:", -res.fun)
else:
    print("优化未成功:", res.message) 
```


```python
import numpy as np
from scipy.optimize import linprog

# 定义目标函数
c1 = np.array([-3, 2])  # 目标函数1
c2 = np.array([4, 3])   # 目标函数2

# 定义约束条件
A = np.array([[2, 3], [2, 1]])
b = np.array([18, 10])

# 定义变量界限
bounds = [(0, None), (0, None)]

# 分别求解每个目标函数的最优解
res1 = linprog(c1, A_ub=A, b_ub=b, bounds=bounds, method='highs')
res2 = linprog(c2, A_ub=A, b_ub=b, bounds=bounds, method='highs')

# 计算理想点
ideal_point = np.array([res1.fun, res2.fun])

# 定义距离度量（这里使用欧几里得距离）
def distance_to_ideal(x, ideal_point):
    return np.sqrt(np.sum((x - ideal_point)**2))

# 定义一个新的目标函数，它是到理想点的距离的倒数
c_new = np.array([distance_to_ideal(res1.fun, ideal_point), distance_to_ideal(res2.fun, ideal_point)])

# 求解新的目标函数
res_new = linprog(c_new, A_ub=A, b_ub=b, bounds=bounds, method='highs')

# 输出结果
print("理想点:", ideal_point)
print("新的目标函数值:", res_new.fun)
print("新的解:", res_new.x)
```

分别求解了两个目标函数的最优解，然后计算了理想点。接着，我们定义了一个新的目标函数，它是到理想点的距离的倒数，并求解了这个新的目标函数。这个新的目标函数试图找到一个解，使得所有目标函数都尽可能接近理想点。
还可以继续完善比如添加迭代，看是否收敛。

多目标规划还有序贯法等一系列方法可以求解，但求解得到的结果却未必是我们最想要的。因为在多目标规划的时候，目标之间不同的人有不同的权衡。比如投资当中，有人更希望收益更大，宁可冒一点风险；但有一些人小心驶得万年船，更看重风险。莎士比亚说，一千个读者就有一千个哈姆雷特，如何对目标做综合其实是一件富有主观性的工作。所以在多目标规划的问题上，我个人其实更倾向于用加权法做综合来解这类问题。

## 3.12  Monte Carlo模拟


Monte Carlo方法则是另一种求解规划时常用的方法。它基于一个事实：大量的重复试验下频率可以估计概率，也就是用大规模的候选解模拟出一个近似值逐步逼近精确解。理论上只要实验次数够多精度够细它可以无限逼近精确解。

我想各位上中学的时候还没忘记蒲丰投针估计圆周率的故事吧，如果不幸忘记了，也还记得撒黄豆估计圆周率的方法吧。在一个正方形中画一个内切圆，往正方形内撒一大把黄豆，通过数出圆里面的黄豆和正方形里面的黄豆之比可以估计圆周率的近似值。这一原理也被广泛用于求函数的定积分。图2.3是一个利用Monte Carlo方法求定积分的例子，通过统计方形中点的个数和曲线下方点的个数之比，就可以近似模拟定积分与方形面积之比。

![[Pasted image 20240626221842.png]]

Monte Carlo方法求线性规划的近似最优解我们可以看一个例子：

**例3.16** 求解下面的线性规划：

将Monte Carlo方法和这个规划都做成函数可以写成如下形式：

```python
from numpy import random as rd

N = 1000000
x_2 = rd.uniform(10, 20.1, N)
x_1 = x_2 + 10
x_3 = rd.uniform(-5, 16, N)
f = float('-inf')
for i in range(N):
    if -x_1[i]+2*x_2[i]+2*x_3[i]>=0 and  x_1[i]+2*x_2[i]+2*x_3[i]<=72:
        result = x_1[i] * x_2[i] * x_3[i]
        if result>f:
            f = result
            final_X = [x_1[i], x_2[i], x_3[i]]
print("""最终得出的最大目标函数值为：%.4f
最终自变量取值为：
x_1 = %.4f
x_2 = %.4f
x_3 = %.4f""" % (f, final_X[0], final_X[1], final_X[2]))
```

上述代码进行重构并添加适当注释
1. 增加变量 final_X` 的初始化，并放在循环之前，以避免在循环中重复初始化。

如果需要代码可以重复（方便验证debug），使用np.random.seed(0)
1. 添加了随机种子，以便结果可以重复。
2. 使用 `np.random.seed(0)` 来设置随机种子，这样每次运行代码时都会得到相同的结果，便于调试和验证。

```python

import numpy as np

# 设置随机种子以确保结果的可重复性
#np.random.seed(0)

# 定义问题规模
N = 1000000

# 生成随机变量
x_2 = np.random.uniform(10, 20.1, N)
x_1 = x_2 + 10
x_3 = np.random.uniform(-5, 16, N)

# 初始化最大目标函数值和对应的变量值
f = float('-inf')
final_X = [None, None, None]

# 遍历所有随机生成的变量值
for i in range(N):
    # 检查是否满足约束条件
    if (-x_1[i] + 2*x_2[i] + 2*x_3[i] >= 0) and (x_1[i] + 2*x_2[i] + 2*x_3[i] <= 72):
        # 计算目标函数值
        result = x_1[i] * x_2[i] * x_3[i]
        # 如果当前目标函数值大于最大值，则更新最大值和对应的变量值
        if result > f:
            f = result
            final_X = [x_1[i], x_2[i], x_3[i]]

# 打印最终结果
print("最终得出的最大目标函数值为：%.4f" % f)
print("最终自变量取值为：")
print("x_1 = %.4f" % final_X[0])
print("x_2 = %.4f" % final_X[1])
print("x_3 = %.4f" % final_X[2])

```

