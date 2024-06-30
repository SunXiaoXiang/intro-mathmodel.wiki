
主要介绍进化计算和群体智能算法中四个最常用的算法。传统的优化算法例如我们在第二章看到的分支定界、蒙特卡洛等方法比较适合于简单的、约束和变量不是那么多的优化。但当优化的变量非常之多，约束非常之多，目标函数形式非常之复杂时我们往往 是求不出最优解的。这时候我们通常使用智能优化算法去求近似解。这些算法由于很多从自然中生物行为规律受到启发故又名“仿生计算”。

## 5.1 遗传算法理论与实现

### 5.1.1 遗传算法

为什么称之为进化计算与群体智能呢？因为它包含的算法种类真的非常之多，诸如蚁群算法，人工鱼群算法，萤火虫群算法，蜂群算法，狼群算法，哈里斯鹰算法……

本章讲解的四个算法是最常用的算法，其它的一些算法虽然灵感上很创新，看起来很炫但实质效果却并没有得到太大的改善。或许运算速度有可能快一些，但从整体来看并没有比本章的这四个算法好多少。

![](https://github.com/SunXiaoXiang/intro-mathmodel/blob/main/img/1.png)

遗传算法是 J.H.Holland 在 1975 年提出，模拟达尔文的遗传选择和自然淘汰的进化过程。这一算法被誉为智能优化算法“根源中的根源”。它被广泛应用于大规模的优化问题，例如非线性规划，离散优化，TSP 问题，VRP 问题，车间调度问题等。

遗传算法就是借鉴了这一点，通过遗传和变异生成一批候选解，然后在逐代进化的过程中一步步逼近最优解。这里补充几个概念定义：

- 染色体：遗传物质的主要载体，是多个遗传因子的集合。
- 基因：遗传操作的最小单元，以一定排列方式构成染色体。
- 个体：染色体带有特征的实体。
- 种群：多个个体组成群体，进化之初的原始群体被称为初始种群。
- 适应度：用于评价个体适应环境程度的函数值。
- 编码：二进制或十进制去表示研究问题的过程。
- 解码：将二进制或十进制还原为原始问题的过程。
- 选择：以一定概率从种群中选择若干个体的过程，选择的基准方法有很多，常见的有适应度比例法、期望值法、轮盘赌法等。
- 交叉：将两个染色体换组的操作，又称重组。
- 变异：遗传因子按一定概率变化的操作。

遗传算法借鉴了生物学的概念，首先需要对问题进行编码，通常是将函数编码为二进制代码以后，随机产生初始种群作为初始解。随后是遗传算法的核心操作之一——选择，通常选择首先要计算出个体的适应度，根据适应度不同来采取不同选择方法进行选择，常用方法有适应度比例法、期望值法、排位次法、轮盘赌法等。

遗传算法基本思想
![](https://github.com/SunXiaoXiang/intro-mathmodel/blob/main/img/2.png)




> 注意：其实遗传算法说起来这么复杂，实际上思想本质上还是一个搜索。从一堆可行解里面搜索最优解，没有方向漫无目的的检索叫暴力搜索，有方向的才叫启发式搜索。遗传算法的方向就是进化。
> 
### 5.1.2 遗传算法的实现

我们以一个二元函数的寻优为例介绍如何实现遗传算法。

**例 9.1** 求下面这个函数的极值：
$$F(x, y) = 100(y - x^2)^2 + (1 - x)^2 \tag{5.1.1}$$

首先，我们定义函数并给出绘图方法：（教材方法）
```python
def F(x, y):
    return 100.0 * (y - x ** 2.0) ** 2.0 + (1 - x) ** 2.0 # 以香蕉函数为例

def plot_3d(ax):
    X = np.linspace(*X_BOUND, 100)
    Y = np.linspace(*Y_BOUND, 100)
    X, Y = np.meshgrid(X, Y)
    Z = F(X, Y)
    ax.plot_surface(X, Y, Z, rstride=1, cstride=1, cmap=cm.coolwarm)
    ax.set_xlabel('x')
    ax.set_ylabel('y')
    ax.set_zlabel('z')
    plt.pause(3)
    plt.show()
```

简单修改后，可以输出绘图
```python
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import cm

def F(x, y):
    return 100.0 * (y - x ** 2.0) ** 2.0 + (1 - x) ** 2.0  # 以香蕉函数为例

def plot_3d(ax, x_bound, y_bound):
    # 生成网格数据
    X = np.linspace(x_bound[0], x_bound[1], 100)
    Y = np.linspace(y_bound[0], y_bound[1], 100)
    X, Y = np.meshgrid(X, Y)
    Z = F(X, Y)
    
    # 绘制3D曲面图
    ax.plot_surface(X, Y, Z, rstride=1, cstride=1, cmap=cm.coolwarm)
    ax.set_xlabel('x')
    ax.set_ylabel('y')
    ax.set_zlabel('z')
    plt.pause(3)
    plt.show()

# 示例调用
if __name__ == "__main__":
    fig, ax = plt.subplots(subplot_kw={"projection": "3d"})
    x_bound = (-2, 2)
    y_bound = (-1, 3)
    plot_3d(ax, x_bound, y_bound)
```
![](https://github.com/SunXiaoXiang/intro-mathmodel/blob/main/img/3.png)

执行遗传算法的第一步是进行编码并初始化种群，随后评估种群适应度。而评估适应度的过程中需要对编码后的算子进行解码，因此，给出解码方法和适应度评估函数：

```python
def get_fitness(pop):
    x, y = translateDNA(pop)
    pred = F(x, y)
    return pred
# return pred - np.min(pred)+1e-3 # 求最大值时的适应度
# return np.max(pred) - pred + 1e-3 # 求最小值时的适应度，通过这一步 fitness 的范围为[0, np.max(pred)-np.min(pred)]

def translateDNA(pop):
    # pop 表示种群矩阵，一行表示一个二进制编码表示的 DNA，矩阵的行数为种群数目
    x_pop = pop[:, 0:DNA_SIZE] # 前 DNA_SIZE 位表示 X
    y_pop = pop[:, DNA_SIZE:] # 后 DNA_SIZE 位表示 Y
    x = x_pop.dot(2 ** np.arange(DNA_SIZE)[::-1]) / float(2 ** DNA_SIZE - 1) * (X_BOUND[1] - X_BOUND[0]) + X_BOUND[0]
    y = y_pop.dot(2 ** np.arange(DNA_SIZE)[::-1]) / float(2 ** DNA_SIZE - 1) * (Y_BOUND[1] - Y_BOUND[0]) + Y_BOUND[0]
    return x, y
```

在迭代过程中，需要不断进行交叉变异等操作。这里给出变异操作的代码：

```python
def mutation(child, MUTATION_RATE=0.003):
    if np.random.rand() < MUTATION_RATE: # 以 MUTATION_RATE 的概率进行变异
        mutate_point = np.random.randint(0, DNA_SIZE) # 随机产生一个实数，代表要变异基因的位置
        child[mutate_point] = child[mutate_point] ^ 1 # 将变异点的二进制为反转
```

交叉操作的代码如下

```python
def crossover_and_mutation(pop, CROSSOVER_RATE=0.8):
    new_pop = []
    for father in pop: # 遍历种群中的每一个个体，将该个体作为父亲
        child = father # 孩子先得到父亲的全部基因（这里我把一串二进制串的那些 0，1 称为基因）
        if np.random.rand() < CROSSOVER_RATE: # 产生子代时不是必然发生交叉，而是以一定的概率发生交叉
            mother = pop[np.random.randint(POP_SIZE)] # 再种群中选择另一个个体，并将该个体作为母亲
            cross_points = np.random.randint(low=0, high=DNA_SIZE * 2) # 随机产生交叉的点
            child[cross_points:] = mother[cross_points:] # 孩子得到位于交叉点后的母亲的基因
            mutation(child) # 每个后代有一定的机率发生变异
        new_pop.append(child)
    return new_pop
```

最终，会对种群进行自然选择，留下适应度高的部分。自然选择的代码形如：

```python
def select(pop, fitness):
    # nature selection wrt pop's fitness
    idx = np.random.choice(np.arange(POP_SIZE), size=POP_SIZE, replace=True,
                           p=(fitness) / (fitness.sum()))
    return pop[idx]
```
完整代码如下：

```python
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import cm
from mpl_toolkits.mplot3d import Axes3D

DNA_SIZE = 24
POP_SIZE = 80
CROSSOVER_RATE = 0.6
MUTATION_RATE = 0.01
N_GENERATIONS = 100
X_BOUND = [-2.048, 2.048]
Y_BOUND = [-2.048, 2.048]
def F(x, y):
    return 100.0 * (y - x ** 2.0) ** 2.0 + (1 - x) ** 2.0  # 以香蕉函数为例
def plot_3d(ax):
    X = np.linspace(*X_BOUND, 100)
    Y = np.linspace(*Y_BOUND, 100)
    X, Y = np.meshgrid(X, Y)
    Z = F(X, Y)
    ax.plot_surface(X, Y, Z, rstride=1, cstride=1, cmap=cm.coolwarm)
    ax.set_xlabel('x')
    ax.set_ylabel('y')
    ax.set_zlabel('z')
    plt.pause(3)
    plt.show()
def get_fitness(pop):
    x, y = translateDNA(pop)
    pred = F(x, y)
    return pred
    # return pred - np.min(pred)+1e-3  # 求最大值时的适应度
    # return np.max(pred) - pred + 1e-3  # 求最小值时的适应度，通过这一步fitness的范围为[0, np.max(pred)-np.min(pred)]
def translateDNA(pop):  # pop表示种群矩阵，一行表示一个二进制编码表示的DNA，矩阵的行数为种群数目
    x_pop = pop[:, 0:DNA_SIZE]  # 前DNA_SIZE位表示X
    y_pop = pop[:, DNA_SIZE:]  # 后DNA_SIZE位表示Y
    x = x_pop.dot(2 ** np.arange(DNA_SIZE)[::-1]) / float(2 ** DNA_SIZE - 1) * (X_BOUND[1] - X_BOUND[0]) + X_BOUND[0]
    y = y_pop.dot(2 ** np.arange(DNA_SIZE)[::-1]) / float(2 ** DNA_SIZE - 1) * (Y_BOUND[1] - Y_BOUND[0]) + Y_BOUND[0]
    return x, y
def crossover_and_mutation(pop, CROSSOVER_RATE=0.8):
    new_pop = []
    for father in pop:  # 遍历种群中的每一个个体，将该个体作为父亲
        child = father  # 孩子先得到父亲的全部基因（这里我把一串二进制串的那些0，1称为基因）
        if np.random.rand() < CROSSOVER_RATE:  # 产生子代时不是必然发生交叉，而是以一定的概率发生交叉
            mother = pop[np.random.randint(POP_SIZE)]  # 再种群中选择另一个个体，并将该个体作为母亲
            cross_points = np.random.randint(low=0, high=DNA_SIZE * 2)  # 随机产生交叉的点
            child[cross_points:] = mother[cross_points:]  # 孩子得到位于交叉点后的母亲的基因
        mutation(child)  # 每个后代有一定的机率发生变异
        new_pop.append(child)
    return new_pop
def mutation(child, MUTATION_RATE=0.003):
    if np.random.rand() < MUTATION_RATE:  # 以MUTATION_RATE的概率进行变异
        mutate_point = np.random.randint(0, DNA_SIZE)  # 随机产生一个实数，代表要变异基因的位置
        child[mutate_point] = child[mutate_point] ^ 1  # 将变异点的二进制为反转
def select(pop, fitness):  # nature selection wrt pop's fitness
    idx = np.random.choice(np.arange(POP_SIZE), size=POP_SIZE, replace=True,
                           p=(fitness) / (fitness.sum()))
    return pop[idx]
def print_info(pop):
    fitness = get_fitness(pop)
    max_fitness_index = np.argmax(fitness)
    print("max_fitness:", fitness[max_fitness_index])
    x, y = translateDNA(pop)
    print("最优的基因型：", pop[max_fitness_index])
    print("(x, y):", (x[max_fitness_index], y[max_fitness_index]))
    print(F(x[max_fitness_index], y[max_fitness_index]))
if __name__ == "__main__":
    fig = plt.figure()
    ax = Axes3D(fig)
    plot_3d(ax)
    pop = np.random.randint(2, size=(POP_SIZE, DNA_SIZE * 2))  # matrix (POP_SIZE, DNA_SIZE)
    for _ in range(N_GENERATIONS):  # 迭代N代
        x, y = translateDNA(pop)
        if 'sca' in locals():
            sca.remove()
        sca = ax.scatter(x, y, F(x, y), c='black', marker='o')
        plt.show()
        plt.pause(0.1)
        pop = np.array(crossover_and_mutation(pop, CROSSOVER_RATE))
        fitness = get_fitness(pop)
        pop = select(pop, fitness)  # 选择生成新的种群
    print_info(pop)
    plot_3d(ax)
```

上述代码在jupyter上未输出，将ax = Axes3D(fig)修改为ax = fig.add_subplot(111, projection='3d')，修改两处后，可以输出图形。
![](https://github.com/SunXiaoXiang/intro-mathmodel/blob/main/img/4.png)


```python
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import cm
from mpl_toolkits.mplot3d import Axes3D

DNA_SIZE = 24
POP_SIZE = 80
CROSSOVER_RATE = 0.6
MUTATION_RATE = 0.01
N_GENERATIONS = 100
X_BOUND = [-2.048, 2.048]
Y_BOUND = [-2.048, 2.048]

def F(x, y):
    return 100.0 * (y - x ** 2.0) ** 2.0 + (1 - x) ** 2.0  # 以香蕉函数为例

def plot_3d(ax):
    X = np.linspace(*X_BOUND, 100)
    Y = np.linspace(*Y_BOUND, 100)
    X, Y = np.meshgrid(X, Y)
    Z = F(X, Y)
    ax.plot_surface(X, Y, Z, rstride=1, cstride=1, cmap=cm.coolwarm)
    ax.set_xlabel('x')
    ax.set_ylabel('y')
    ax.set_zlabel('z')
    plt.pause(3)
    plt.show()

def get_fitness(pop):
    x, y = translateDNA(pop)
    pred = F(x, y)
    return pred - np.min(pred) + 1e-3  # 求最大值时的适应度
    # return np.max(pred) - pred + 1e-3  # 求最小值时的适应度，通过这一步fitness的范围为[0, np.max(pred)-np.min(pred)]

def translateDNA(pop):  # pop表示种群矩阵，一行表示一个二进制编码表示的DNA，矩阵的行数为种群数目
    x_pop = pop[:, 0:DNA_SIZE]  # 前DNA_SIZE位表示X
    y_pop = pop[:, DNA_SIZE:]  # 后DNA_SIZE位表示Y
    x = x_pop.dot(2 ** np.arange(DNA_SIZE)[::-1]) / float(2 ** DNA_SIZE - 1) * (X_BOUND[1] - X_BOUND[0]) + X_BOUND[0]
    y = y_pop.dot(2 ** np.arange(DNA_SIZE)[::-1]) / float(2 ** DNA_SIZE - 1) * (Y_BOUND[1] - Y_BOUND[0]) + Y_BOUND[0]
    return x, y

def crossover_and_mutation(pop, CROSSOVER_RATE=0.8):
    new_pop = []
    for father in pop:  # 遍历种群中的每一个个体，将该个体作为父亲
        child = father  # 孩子先得到父亲的全部基因（这里我把一串二进制串的那些0，1称为基因）
        if np.random.rand() < CROSSOVER_RATE:  # 产生子代时不是必然发生交叉，而是以一定的概率发生交叉
            mother = pop[np.random.randint(POP_SIZE)]  # 再种群中选择另一个个体，并将该个体作为母亲
            cross_points = np.random.randint(low=0, high=DNA_SIZE * 2)  # 随机产生交叉的点
            child[cross_points:] = mother[cross_points:]  # 孩子得到位于交叉点后的母亲的基因
        mutation(child)  # 每个后代有一定的机率发生变异
        new_pop.append(child)
    return np.array(new_pop)

def mutation(child, MUTATION_RATE=0.003):
    if np.random.rand() < MUTATION_RATE:  # 以MUTATION_RATE的概率进行变异
        mutate_point = np.random.randint(0, DNA_SIZE * 2)  # 随机产生一个实数，代表要变异基因的位置
        child[mutate_point] = child[mutate_point] ^ 1  # 将变异点的二进制为反转

def select(pop, fitness):  # nature selection wrt pop's fitness
    idx = np.random.choice(np.arange(POP_SIZE), size=POP_SIZE, replace=True,
                           p=(fitness) / (fitness.sum()))
    return pop[idx]

def print_info(pop):
    fitness = get_fitness(pop)
    max_fitness_index = np.argmax(fitness)
    print("max_fitness:", fitness[max_fitness_index])
    x, y = translateDNA(pop)
    print("最优的基因型：", pop[max_fitness_index])
    print("(x, y):", (x[max_fitness_index], y[max_fitness_index]))
    print(F(x[max_fitness_index], y[max_fitness_index]))

if __name__ == "__main__":
    fig = plt.figure()
    ax = fig.add_subplot(111, projection='3d')
    plot_3d(ax)
    pop = np.random.randint(2, size=(POP_SIZE, DNA_SIZE * 2))  # matrix (POP_SIZE, DNA_SIZE)
    for _ in range(N_GENERATIONS):  # 迭代N代
        x, y = translateDNA(pop)
        if 'sca' in locals():
            sca.remove()
        sca = ax.scatter(x, y, F(x, y), c='black', marker='o')
        plt.show()
        plt.pause(0.1)
        pop = crossover_and_mutation(pop, CROSSOVER_RATE)
        fitness = get_fitness(pop)
        pop = select(pop, fitness)  # 选择生成新的种群
    print_info(pop)
    plot_3d(ax)
```

事实上，在第三章中我们其实也见到过，Python 的 scikit-opt 库也可以实现遗传算法。这里我们以两个案例介绍 sko 中遗传算法的使用。


**例 9.2** 求下面这个函数的极值：
$$ F(x, y) = x^2 + y^2 + \sin(x) + (1 - 0.001)x^2 \tag{5.1.2}$$

代码如下：

```python
import numpy as np
from sko.GA import GA

def schaffer(p):
    '''This function has plenty of local minimum, with strong shocks
    global minimum at (0,0) with value 0'''
    x1, x2 = p
    x = np.square(x1) + np.square(x2)
    return 0.5 + (np.square(np.sin(x)) - 0.5) / np.square(1 + 0.001 * x)

ga = GA(func=schaffer, n_dim=2, size_pop=50, max_iter=800, prob_mut=0.001, lb=[-1, -1], ub=[1, 1], precision=1e-7)
best_x, best_y = ga.run()
print('best_x:', best_x, '\n', 'best_y:', best_y)
```

最终搜索到的最优解为 $[0,0]$。在迭代过程中的损失函数曲线也可以进行绘制：

```python
import pandas as pd
import matplotlib.pyplot as plt
Y_history = pd.DataFrame(ga.all_history_Y)
fig, ax = plt.subplots(2, 1)
ax[0].plot(Y_history.index, Y_history.values, '.', color='red')
Y_history.min(axis=1).cummin().plot(kind='line')
plt.show()
```

完整代码如下：
```python
import numpy as np
from sko.GA import GA
import pandas as pd
import matplotlib.pyplot as plt

def schaffer(p):
    '''This function has plenty of local minimum, with strong shocks
    global minimum at (0,0) with value 0'''
    x1, x2 = p
    x = np.square(x1) + np.square(x2)
    return 0.5 + (np.square(np.sin(x)) - 0.5) / np.square(1 + 0.001 * x)

# 初始化遗传算法
ga = GA(func=schaffer, n_dim=2, size_pop=50, max_iter=800, prob_mut=0.001, lb=[-1, -1], ub=[1, 1], precision=1e-7)

# 运行遗传算法
best_x, best_y = ga.run()
print('best_x:', best_x, '\n', 'best_y:', best_y)

# 记录历史适应度值
Y_history = pd.DataFrame(ga.all_history_Y)

# 绘制适应度值历史记录
fig, ax = plt.subplots(2, 1, figsize=(12, 8))
ax[0].plot(Y_history.index, Y_history.values, '.', color='red')
ax[0].set_title('Fitness Value History')
ax[0].set_xlabel('Generation')
ax[0].set_ylabel('Fitness Value')

# 绘制最小适应度值的累积最小值
Y_history.min(axis=1).cummin().plot(kind='line', ax=ax[1])
ax[1].set_title('Cumulative Minimum Fitness Value')
ax[1].set_xlabel('Generation')
ax[1].set_ylabel('Minimum Fitness Value')

plt.tight_layout()
plt.show()
```

所得到的适应度函数随迭代轮次的变化曲线如图所示：
![](https://github.com/SunXiaoXiang/intro-mathmodel/blob/main/img/5.png)

<center>图9.4 遗传算法的迭代曲线</center>

**例 9.3** 利用遗传算法解 TSP 问题

我们可以先创建数据点的横纵坐标，并定义目标函数为回路的距离之和：

```python
import numpy as np
from scipy import spatial
import matplotlib.pyplot as plt

num_points = 50
points_coordinate = np.random.rand(num_points, 2) # generate coordinate of points
distance_matrix = spatial.distance.cdist(points_coordinate, points_coordinate, metric='euclidean')

def cal_total_distance(routine):
    '''The objective function. input routine, return total distance.
    cal_total_distance(np.arange(num_points))'''
    num_points, = routine.shape
    return sum([distance_matrix[routine[i % num_points], routine[(i + 1) % num_points]] for i in range(num_points)])
```

在 sko 中，有专门用于解决 TSP 问题的接口 `GA_TSP` 来通过遗传算法解决 TSP 问题。例如，我们看到下面的代码：

```python
from sko.GA import GA_TSP
ga_tsp = GA_TSP(func=cal_total_distance, n_dim=num_points, size_pop=50, max_iter=500, prob_mut=1)
best_points, best_distance = ga_tsp.run()
fig, ax = plt.subplots(1, 2)
best_points_ = np.concatenate([best_points, [best_points[0]]])
best_points_coordinate = points_coordinate[best_points_, :]
ax[0].plot(best_points_coordinate[:, 0], best_points_coordinate[:, 1], 'o-r')
ax[1].plot(ga_tsp.generation_best_Y)
plt.show()
```

完整代码如下：
```python
import numpy as np
from scipy import spatial
import matplotlib.pyplot as plt
from sko.GA import GA_TSP

num_points = 50
points_coordinate = np.random.rand(num_points, 2)  # generate coordinate of points
distance_matrix = spatial.distance.cdist(points_coordinate, points_coordinate, metric='euclidean')

def cal_total_distance(routine):
    '''The objective function. input routine, return total distance.
    cal_total_distance(np.arange(num_points))'''
    num_points, = routine.shape
    return sum([distance_matrix[routine[i % num_points], routine[(i + 1) % num_points]] for i in range(num_points)])

# 初始化遗传算法
ga_tsp = GA_TSP(func=cal_total_distance, n_dim=num_points, size_pop=50, max_iter=500, prob_mut=1)

# 运行遗传算法
best_points, best_distance = ga_tsp.run()

# 绘制结果
fig, ax = plt.subplots(1, 2, figsize=(14, 6))
best_points_ = np.concatenate([best_points, [best_points[0]]])
best_points_coordinate = points_coordinate[best_points_, :]
ax[0].plot(best_points_coordinate[:, 0], best_points_coordinate[:, 1], 'o-r')
ax[0].set_title('Optimal Route')
ax[0].set_xlabel('X Coordinate')
ax[0].set_ylabel('Y Coordinate')

ax[1].plot(ga_tsp.generation_best_Y)
ax[1].set_title('Best Distance per Generation')
ax[1].set_xlabel('Generation')
ax[1].set_ylabel('Distance')

plt.tight_layout()
plt.show()
```

最终得到的 TSP 回路路径与适应度函数变化曲线如图所示：

![](https://github.com/SunXiaoXiang/intro-mathmodel/blob/main/img/6.png)

<center>图9.5 使用遗传算法解TSP问题</center>

**例 9.4** 使用遗传算法进行数据拟合

我们随机生成一组数据点：

```python
x_true = np.linspace(-1.2, 1.2, 30)
y_true = x_true ** 3 - x_true + 0.4 * np.random.rand(30)
plt.plot(x_true, y_true, 'o')
```

我们使用 sko 库中的遗传算法(GA) 进行拟合：

```python
def f_fun(x, a, b, c, d):
    return a * x ** 3 + b * x ** 2 + c * x + d

def obj_fun(p):
    a, b, c, d = p
    residuals = np.square(f_fun(x_true, a, b, c, d) - y_true).sum()
    return residuals

ga = GA(func=obj_fun, n_dim=4, size_pop=100, max_iter=500, lb=[-2] * 4, ub=[2] * 4)

best_params, residuals = ga.run()
print('best_x:', best_params, '\n', 'best_y:', residuals)
y_predict = f_fun(x_true, *best_params)
fig, ax = plt.subplots()
ax.plot(x_true, y_true, 'o')
ax.plot(x_true, y_predict, '-')
plt.show()
# best_x: [ 0.93360083 -0.0612649 -0.98437051 0.27416942] best_y: [0.2066883]
```

完整代码如下：
```python
import numpy as np
import matplotlib.pyplot as plt
from sko.GA import GA

# 生成数据
x_true = np.linspace(-1.2, 1.2, 30)
y_true = x_true ** 3 - x_true + 0.4 * np.random.rand(30)

# 定义拟合函数
def f_fun(x, a, b, c, d):
    return a * x ** 3 + b * x ** 2 + c * x + d

# 定义目标函数
def obj_fun(p):
    a, b, c, d = p
    residuals = np.square(f_fun(x_true, a, b, c, d) - y_true).sum()
    return residuals

# 初始化遗传算法
ga = GA(func=obj_fun, n_dim=4, size_pop=100, max_iter=500, lb=[-2] * 4, ub=[2] * 4)

# 运行遗传算法
best_params, residuals = ga.run()
print('best_x:', best_params, '\n', 'best_y:', residuals)

# 计算预测值
y_predict = f_fun(x_true, *best_params)

# 绘制结果
fig, ax = plt.subplots()
ax.plot(x_true, y_true, 'o', label='True Data')
ax.plot(x_true, y_predict, '-', label='Fitted Curve')
ax.legend()
plt.show()
```

![](https://github.com/SunXiaoXiang/intro-mathmodel/blob/main/img/7.png)

<center>图9.6 遗传算法解数据拟合问题</center>


## 5.2 粒子群算法理论与实现

### 5.2.1 粒子群算法

现在假设一群鸟在一块有食物的区域内，它们都瞎了都不知道食物在哪里，但知道当前位置与食物的距离。最简单的方法就是搜寻目前离食物最近的鸟的区域。那我现在把这个区域看做是函数的搜索空间，每个鸟被抽象为一个粒子（物理意义上的质点），每个粒子有一个适应度和速度描述飞行方向和距离。粒子通过分析当前最优粒子在解空间中的运动过程去搜索最优解。设微粒群体规模为 $N$，其中每个微粒在 $D$ 维空间中的坐标位置可表示为 $X_{i}=(x_{i,1},x_{i,2},…,x_{i,D})$，微粒 i 的速度定义为每次迭代中微粒移动的距离，表示为 $V_i=(v_{i,1},v_{i,2},…,v_{i,D})$，$P_i$ 表示微粒 $i$ 所经历的最好位置，$P_g$ 为群体中所有微粒所经过的最好位置，则微粒 $i$ 在第 $d$ 维子空间中的飞行速度 $v_{i,d}$ 根据下式进行调整：

$$ v_{i,d}^{t+1} = w \cdot v_{i,d}^{t} + c_1 \cdot \text{Rand}() \cdot (p_{i,d}^t - x_{i,d}^{t}) + c_2 \cdot \text{Rand}() \cdot (p_{g,d}^t - x_{i,d}^{t}) \tag{5.2.1}$$

在这个过程中，每次运动的时间间隔被视作单位 $1$，那么速度实际上也可以用于描述下一个时间间隔的移动方向和移动距离。

$$ x_{i,d}^{t+1} = x_{i,d}^{t} + v_{i,d}^{t+1} \tag{5.2.2}$$

第一项为微粒先前速度乘一个权值进行加速，表示微粒对当前自身速度状态的信任，依据自身的速度进行惯性运动，因此称这个权值为惯性权值。第二项为微粒当前位置与自身最优位置之间的距离，为认知部分，表示微粒本身的思考，即微粒的运动来源于自己经验的部分。第三项为微粒当前位置与群体最优位置之间的距离，为社会部分，表示微粒间的信息共享与相互合作，即微粒的运动中来源于群体中其他微粒经验的部分。

粒子群算法基本流程：

1. 初始化：随机初始化每一微粒的位置和速度。
2. 评估：依据适应度函数计算每个微粒的适应度值，以作为判断每一微粒之好坏。
3. 寻找个体最优解：找出每一微粒到目前为止的搜寻过程中最佳解，这个最佳解称为 Pbest。
4. 寻找群体最优解：找出所有微粒到目前为止所搜寻到的整体最佳解，此最佳解称之为 Gbest。
5. 更新每一微粒的速度与位置。
6. 回到步骤 2 继续执行，直到获得一个令人满意的结果或符合终止条件为止。

粒子群算法的工作流程如图

![](https://github.com/SunXiaoXiang/intro-mathmodel/blob/main/img/8.png)

### 5.2.2 粒子群算法的实现

**例 9.5** 求下面这个函数的极值：
$$F(x, y) = 3\cos(x y) + x + y^2 \tag{9.2.3}
$$
我们可以先通过它的图像来观察它的性质：

```python
import numpy as np
import matplotlib.pyplot as plt
X = np.arange(-4 ,4 ,0.01)
Y = np.arange(-4 ,4 ,0.01)
x, y = np.meshgrid(X ,Y)
Z = 3*np.cos(x * y) + x + y**2
# 作图
fig = plt.figure(figsize=(10,15))
ax3 = plt.axes(projection = "3d")
ax3.plot_surface(x,y,Z ,cmap = "rainbow")
plt.show()
```

输出图形如下
![](https://github.com/SunXiaoXiang/intro-mathmodel/blob/main/img/9.png)

从图中可以看到函数有多个极值点，我们使用粒子群算法找到函数的全局最优点。对上述过程进行复现的完整代码如下：

```python
import numpy as np
# 初始化种群，群体规模，每个粒子的速度和规模
N = 100 # 种群数目
D = 2 # 维度
T = 200 # 最大迭代次数
c1 = c2 = 1.5 # 个体学习因子与群体学习因子
w_max = 0.8 # 权重系数最大值
w_min = 0.4 # 权重系数最小值
x_max = 4 # 每个维度最大取值范围，如果每个维度不一样，那么可以写一个数组，下面代码依次需要改变
x_min = -4 # 同上
v_max = 1 # 每个维度粒子的最大速度
v_min = -1 # 每个维度粒子的最小速度

# 定义适应度函数
def func(x):
    return 3 * np.cos(x[0] * x[1]) + x[0] + x[1] ** 2

# 初始化种群个体
x = np.random.rand(N, D) * (x_max - x_min) + x_min # 初始化每个粒子的位置
v = np.random.rand(N, D) * (v_max - v_min) + v_min # 初始化每个粒子的速度
# 初始化个体最优位置和最优值
p = x # 用来存储每一个粒子的历史最优位置
p_best = np.ones((N, 1)) # 每行存储的是最优值
for i in range(N): # 初始化每个粒子的最优值，此时就是把位置带进去，把适应度值计算出来
    p_best[i] = func(x[i, :])
# 初始化全局最优位置和全局最优值
g_best = 100 #设置真的全局最优值
gb = np.ones(T) # 用于记录每一次迭代的全局最优值
x_best = np.ones(D) # 用于存储最优粒子的取值

# 按照公式依次迭代直到满足精度或者迭代次数
for i in range(T):
    for j in range(N):
        # 个更新个体最优值和全局最优值
        if p_best[j] > func(x[j,:]):
            p_best[j] = func(x[j,:])
            p[j,:] = x[j,:].copy()
        # p_best[j] = func(x[j,:]) if func(x[j,:]) < p_best[j] else p_best[j]
        # 更新全局最优值
        if g_best > p_best[j]:
            g_best = p_best[j]
            x_best = x[j,:].copy() # 一定要加 copy，否则后面 x[j,:]更新也会将 x_best 更新
        # 计算动态惯性权重
        w = w_max - (w_max - w_min) * i / T
        # 更新位置和速度
        v[j, :] = w * v[j, :] + c1 * np.random.rand(1) * (p[j, :] - x[j, :]) + c2 * np.random.rand(1) * (x_best - x[j, :])
        x[j, :] = x[j, :] + v[j, :]
        # 边界条件处理
        for ii in range(D):
            if (v[j, ii] > v_max) or (v[j, ii] < v_min):
                v[j, ii] = v_min + np.random.rand(1) * (v_max - v_min)
            if (x[j, ii] > x_max) or (x[j, ii] < x_min):
                x[j, ii] = x_min + np.random.rand(1) * (x_max - x_min)
        # 记录历代全局最优值
        gb[i] = g_best
    print("最优值为", gb[T - 1],"最优位置为",x_best)
    plt.plot(range(T),gb)
    plt.xlabel("迭代次数")
    plt.ylabel("适应度值")
    plt.title("适应度进化曲线")
    plt.show()
```

将代码做一下修改并输出图形
1. **初始化个体最优值**：
    - 原代码：`p_best = np.ones((N, 1))` 并使用循环初始化每个粒子的最优值。
    - 修改后：`p_best = np.array([func(x[i, :]) for i in range(N)])` 使用列表推导式初始化每个粒子的最优值，更加简洁高效。    
2. **初始化全局最优值**：
    - 原代码：`g_best = 100` 和 `x_best = np.ones(D)` 手动设置全局最优值和最优位置。
    - 修改后：`g_best = np.min(p_best)` 和 `x_best = x[np.argmin(p_best)].copy()` 使用 `np.min` 和 `np.argmin` 函数自动找到初始的全局最优值和对应的最优位置。
3. **更新位置和速度**：
    - 原代码：使用嵌套循环更新每个粒子的速度和位置。
    - 修改后：使用 `np.random.rand(N, D)` 生成随机数矩阵 `r1` 和 `r2`，以便同时更新所有粒子的速度和位置，提高了代码的效率。
4. **边界条件处理**：
    - 原代码：使用嵌套循环和条件判断处理每个粒子的速度和位置的边界条件。
    - 修改后：使用 `np.clip` 函数将速度和位置限制在指定的范围内，简化了代码并提高了效率。
5. **记录历代全局最优值**：
    - 原代码：在每次迭代中手动记录全局最优值。
    - 修改后：在每次迭代中记录全局最优值 `gb[i]`，并在最后打印和绘图。
修改后完整代码：

```python
import numpy as np
import matplotlib.pyplot as plt

# 初始化种群，群体规模，每个粒子的速度和规模
N = 100  # 种群数目
D = 2    # 维度
T = 200  # 最大迭代次数
c1 = c2 = 1.5  # 个体学习因子与群体学习因子
w_max = 0.8  # 权重系数最大值
w_min = 0.4  # 权重系数最小值
x_max = 4  # 每个维度最大取值范围
x_min = -4  # 每个维度最小取值范围
v_max = 1  # 每个维度粒子的最大速度
v_min = -1  # 每个维度粒子的最小速度

# 定义适应度函数
def func(x):
    return 3 * np.cos(x[0] * x[1]) + x[0] + x[1] ** 2

# 初始化种群个体
x = np.random.rand(N, D) * (x_max - x_min) + x_min  # 初始化每个粒子的位置
v = np.random.rand(N, D) * (v_max - v_min) + v_min  # 初始化每个粒子的速度

# 初始化个体最优位置和最优值
p = x.copy()  # 用来存储每一个粒子的历史最优位置
p_best = np.array([func(x[i, :]) for i in range(N)])  # 初始化每个粒子的最优值

# 初始化全局最优位置和全局最优值
g_best = np.min(p_best)  # 设置真的全局最优值
gb = np.zeros(T)  # 用于记录每一次迭代的全局最优值
x_best = x[np.argmin(p_best)].copy()  # 用于存储最优粒子的取值

# 按照公式依次迭代直到满足精度或者迭代次数
for i in range(T):
    for j in range(N):
        # 更新个体最优值和全局最优值
        if p_best[j] > func(x[j, :]):
            p_best[j] = func(x[j, :])
            p[j, :] = x[j, :].copy()
        # 更新全局最优值
        if g_best > p_best[j]:
            g_best = p_best[j]
            x_best = x[j, :].copy()  # 一定要加 copy，否则后面 x[j,:]更新也会将 x_best 更新
    # 计算动态惯性权重
    w = w_max - (w_max - w_min) * i / T
    # 更新位置和速度
    r1 = np.random.rand(N, D)
    r2 = np.random.rand(N, D)
    v = w * v + c1 * r1 * (p - x) + c2 * r2 * (x_best - x)
    x = x + v
    # 边界条件处理
    v = np.clip(v, v_min, v_max)
    x = np.clip(x, x_min, x_max)
    # 记录历代全局最优值
    gb[i] = g_best

print("最优值为", gb[T - 1], "最优位置为", x_best)
plt.plot(range(T), gb)
plt.xlabel("迭代次数")
plt.ylabel("适应度值")
plt.title("适应度进化曲线")
plt.show()
```

可以得到适应度的进化曲线如图
![](https://github.com/SunXiaoXiang/intro-mathmodel/blob/main/img/10.png)


同样的，在 sko 中有 `PSO` 方法提供了粒子群算法的接口。例如，下面两个例子都可以使用 `PSO` 接口进行求解。

**例 9.6** 求下面这个函数的极值：
$$ F(x) = x_1^2 + (x_2 - 0.05)^2 + x_3^2, \quad x_{3} \geqslant 0.05 \tag{5.2.4}$$

使用 `sko.PSO` 提供的 `PSO` 方法解决这个问题的代码如下：

```python
from sko.PSO import PSO
def demo_func(x):
    x1, x2, x3 = x
    return x1 ** 2 + (x2 - 0.05) ** 2 + x3 ** 2
pso = PSO(func=demo_func, dim=3, pop=40, max_iter=150, lb=[0, -1, 0.5], ub=[1, 1, 1], w=0.8, c1=0.5, c2=0.5)
pso.run()
print('best_x is ', pso.gbest_x, 'best_y is', pso.gbest_y)
plt.plot(pso.gbest_y_hist)
plt.show()
# best_x is [0. 0.05 0.5 ] best_y is [0.25]
```
\

<center>图9.10 适应度的变化</center>

**例 9.7** 利用粒子群算法解 TSP 问题

与遗传算法类似，粒子群算法也提供了针对 TSP 问题的接口。完整代码如下：

```python
from sko.PSO import PSO_TSP
from scipy import spatial
distance_matrix = spatial.distance.cdist(points_coordinate, points_coordinate, metric='euclidean')

def cal_total_distance(routine):
    '''The objective function. input routine, return total distance.
    cal_total_distance(np.arange(num_points))'''
    num_points, = routine.shape
    return sum([distance_matrix[routine[i % num_points], routine[(i + 1) % num_points]] for i in range(num_points)])

pso_tsp = PSO_TSP(func=cal_total_distance, n_dim=num_points, size_pop=200, max_iter=800, w=0.8, c1=0.1, c2=0.1)
best_points, best_distance = pso_tsp.run()
print('best_distance', best_distance)
fig, ax = plt.subplots(1, 2)
best_points_ = np.concatenate([best_points, [best_points[0]]])
best_points_coordinate = points_coordinate[best_points_, :]
ax[0].plot(best_points_coordinate[:, 0], best_points_coordinate[:, 1], 'o-r')
ax[1].plot(pso_tsp.gbest_y_hist)
plt.show()
```

代码运行有问题，修改中todo。
（教材的结果是）最优距离为 $4.5485$，得到的结果如图

## 5.3 蚁群算法理论与实现
### 5.3.1 蚁群算法

通过模拟自然界蚂蚁搜索路径的行为提出来的一种新型的模拟进化算法。
蚁群算法的规则如下：
- 初始化：为每条边上的初始信息素和蚂蚁进行赋值。
- 如果满足算法外循环的停止规则则停止计算并输出最优解；否则蚂蚁们统统从起点出发，将走过的路径添加到集合中。
- 对每一只蚂蚁，按照信息素浓度分配各个路径的概率，并选择路径同时留下信息素。
  分配规则如下：$$ p_{i,j} = \frac{\tau_{i,j}^{\alpha} \cdot \eta_{i,j}^{\beta}}{\sum_{k=0}^{n-1} \tau_{ik}^{\alpha} \cdot \eta_{ik}^{\beta}} \tag{5.2.5}$$
  其中，$\tau_{i,j}$ 是从节点 $i$ 到节点 $j$ 的信息素浓度，$\eta_{i,j}$ 是启发式因子，通常是距离的倒数，$\alpha$ 和 $\beta$ 是参数。
- 按照一定规则对最短路径上的信息素增强，其他路径上的信息素进行挥发。定义最短路径为 $W$，挥发的规则形如：$$ \tau_{i,j} \leftarrow (1 - \rho) \tau_{i,j} + \Delta \tau_{i,j} \tag{5.2.6}$$
  其中，$\rho$ 是挥发率，$\Delta \tau_{i,j}$ 是路径 $i$ 到 $j$ 上新增的信息素量。

> 注意：蚁群算法的过程中边上信息素的一些状态和蚂蚁的行进信息可以用一个表格（数组）存储起来，这个表叫禁忌表。

蚁群算法的流程如图

![](https://github.com/SunXiaoXiang/intro-mathmodel/blob/main/img/11.png)

### 5.3.2 蚁群算法的实现

我们可以用面向对象的方式提供一种蚁群算法的实现

```python
import numpy as np
import matplotlib.pyplot as plt

class ACO:
    def __init__(self, parameters):
        # 初始化
        self.NGEN = parameters[0] # 迭代的代数
        self.pop_size = parameters[1] # 种群大小
        self.var_num = len(parameters[2]) # 变量个数
        self.bound = [] # 变量的约束范围
        self.bound.append(parameters[2])
        self.bound.append(parameters[3])
        self.pop_x = np.zeros((self.pop_size, self.var_num)) # 所有蚂蚁的位置
        self.g_best = np.zeros((1, self.var_num)) # 全局蚂蚁最优的位置

        # 初始化第 0 代初始全局最优解
        temp = -1
        for i in range(self.pop_size):
            for j in range(self.var_num):
                self.pop_x[i][j] = np.random.uniform(self.bound[0][j], self.bound[1][j])
            fit = self.fitness(self.pop_x[i])
            if fit > temp:
                self.g_best = self.pop_x[i]
                temp = fit

    def fitness(self, ind_var):
        ""“个体适应值计算""“
        x1 = ind_var[0]
        x2 = ind_var[1]
        x3 = ind_var[2]
        y = 4*x1 ** 2 + 2*x2 + x3 ** 3
        return y

    def update_operator(self, gen, t, t_max):
        ""“更新算子：根据概率更新下一时刻的位置""“
        rou = 0.8 # 信息素挥发系数
        Q = 1 # 信息释放总量
        lamda = 1 / gen
        pi = np.zeros(self.pop_size)
        for i in range(self.pop_size):
            for j in range(self.var_num):
                pi[i] = (t_max - t[i]) / t_max
            # 更新位置
            if pi[i] < np.random.uniform(0, 1):
                self.pop_x[i][j] = self.pop_x[i][j] + np.random.uniform(-1, 1) * lamda
            else:
                self.pop_x[i][j] = self.pop_x[i][j] + np.random.uniform(-1, 1) * (
                self.bound[1][j] - self.bound[0][j]) / 2
            # 越界保护
            if self.pop_x[i][j] < self.bound[0][j]:
                self.pop_x[i][j] = self.bound[0][j]
            if self.pop_x[i][j] > self.bound[1][j]:
                self.pop_x[i][j] = self.bound[1][j]
            # 更新 t 值
            t[i] = (1 - rou) * t[i] + Q * self.fitness(self.pop_x[i])
        # 更新全局最优值
        for i in range(self.pop_size):
            if self.fitness(self.pop_x[i]) > self.fitness(self.g_best):
                self.g_best = self.pop_x[i].copy()
        t_max = np.max(t)
        return t_max, t

    def main(self):
        popobj = []
        best = np.zeros((1, self.var_num))[0]
        for gen in range(1, self.NGEN + 1):
            if gen == 1:
                tmax, t = self.update_operator(gen, np.array(list(map(self.fitness, self.pop_x))),
                                                 np.max(np.array(list(map(self.fitness, self.pop_x)))))
            else:
                tmax, t = self.update_operator(gen, t, tmax)
            print('############ Generation {} ############'.format(str(gen)))
            print(self.g_best)
            print(self.fitness(self.g_best))
            if self.fitness(self.g_best) > self.fitness(best):
                best = self.g_best.copy()
                popobj.append(self.fitness(best))
                print('最好的位置：{}'.format(best))
                print('最大的函数值：{}'.format(self.fitness(best)))
            print("---- End of (successful) Searching ----")
        plt.figure()
        plt.title("Figure1")
        plt.xlabel("iterators", size=14)
        plt.ylabel("fitness", size=14)
        t = [t for t in range(1, self.NGEN + 1)]
        plt.plot(t, popobj, color='b', linewidth=2)
        plt.show()

if __name__ == '__main__':
    NGEN = 100
    popsize = 50
    low = [1, 1, 1]
    up = [30, 30, 30]
    parameters = [NGEN, popsize, low, up]
    aco = ACO(parameters)
    aco.main()
```

如果使用 sko 工具，`sko.ACA` 也提供了蚁群算法的接口。蚁群算法在解决 TSP 问题中有着重要作用，例如，使用下面的代码利用蚁群算法解决 TSP 问题：

```python
import numpy as np
from scipy import spatial
import matplotlib.pyplot as plt
num_points = 50
points_coordinate = np.random.rand(num_points, 2) # generate coordinate of points
distance_matrix = spatial.distance.cdist(points_coordinate, points_coordinate, metric='euclidean')

def cal_total_distance(routine):
    '''The objective function. input routine, return total distance.
    cal_total_distance(np.arange(num_points))'''
    num_points, = routine.shape
    return sum([distance_matrix[routine[i % num_points], routine[(i + 1) % num_points]] for i in range(num_points)])

from sko.ACA import ACA_TSP
aca = ACA_TSP(func=cal_total_distance, n_dim=num_points,
              size_pop=50, max_iter=200,
              distance_matrix=distance_matrix)
best_points, best_distance = aca.run()
print(best_points)
print(best_distance)
fig, ax = plt.subplots(1, 2)
best_points_ = np.concatenate([best_points, [best_points[0]]])
best_points_coordinate = points_coordinate[best_points_, :]
ax[0].plot(best_points_coordinate[:, 0], best_points_coordinate[:, 1], 'o-r')
ax[1].plot(aca.generation_best_Y)
plt.show()
```

## 5.4 模拟退火算法理论与实现

模拟退火算法由 Kirkpatrick 等提出，能有效的解决局部最优解问题。它不同于前面基于生物的进化和群体智能，它是基于物理学定律提出的方法。
### 5.4.1 模拟退火算法
模拟退火算法(Simulated Annealing, SA)的思想借鉴于固体的退火原理，当固体的温度很高的时候，内能比较大，固体的内部粒子处于快速无序运动，当温度慢慢降低的过程中，固体的内能减小，粒子的慢慢趋于有序，最终，当固体处于常温时，内能达到最小，此时，粒子最为稳定。模拟退火算法便是基于这样的原理设计而成。

模拟退火算法来源于晶体冷却的过程，如果固体不处于最低能量状态，给固体加热再冷却，随着温度缓慢下降，固体中的原子按照一定形状排列，形成高密度、低能量的有规则晶体，对应于算法中的全局最优解。而如果温度下降过快，可能导致原子缺少足够的时间排列成晶体的结构，结果产生了具有较高能量的非晶体，这就是局部最优解。因此就可以根据退火的过程，给其在增加一点能量，然后再冷却，如果增加能量，跳出了局部最优解，本次退火就是成功的。

模拟退火算法包含两个部分即 **Metropolis 准则**和**退火过程**。Metropolis 准则以概率来接受新状态，而不是使用完全确定的规则，称为 Metropolis 准则，计算量较低。从某一个解到新解本质上是衡量其能量变化，若能量向递减的方向跃迁则接受这一次迭代，若能量反而增大，并不是一定拒绝而是以一定的采样概率接受。这一概率值满足 Metropolis 定义：
$$ P = \exp\left(-\frac{E_{new} - E_{old}}{T}\right) \tag{5.4.1}$$

直接使用 Metropolis 算法可能会导致寻优速度太慢，以至于无法实际使用，为了确保在有限的时间收敛，必须设定控制算法收敛的参数，在上面的公式中，可以调节的参数就是 $T$，$T$ 如果过大，就会导致退火太快，达到局部最优值就会结束迭代，如果取值较小，则计算时间会增加，实际应用中采用退火温度表，在退火初期采用较大的 $T$ 值，随着退火的进行，逐步降低。

模拟退火的过程如图
![](https://github.com/SunXiaoXiang/intro-mathmodel/blob/main/img/12.png)

> 注意：速度上模拟退火和粒子群都很快，但模拟退火略快一些，比遗传更快，蚁群的速度是最慢的。但粒子群求解大规模函数极值的时候容易碰到边界陷入的情况。模拟退火则相对比较稳定一些。

5.4.2 模拟退火算法的实现
**例 9.8** 求下面这个函数的极值：
$$ y = x^3 - 60x^2 - 4x + 6 \tag{5.4.2}$$

使用 python 对模拟退火算法进行编程的代码如下：

```python
import numpy as np
import math

def aimFunction(x):
    y = x ** 3 - 60 * x ** 2 - 4 * x + 6
    return y

x = [i / 10 for i in range(1000)]
y = [0 for i in range(1000)]
for i in range(1000):
    y[i] = aimFunction(x[i])

plt.plot(x, y)
plt.show()

T = 1000 # initiate temperature
Tmin = 10 # minimum value of temperature
x = np.random.uniform(low=0, high=100) # initiate x
k = 50 # times of internal circulation

y = 0 # initiate result
t = 0 # time
while T >= Tmin:
    for i in range(k):
        # calculate y
        y = aimFunction(x)
        # generate a new x in the neighboorhood of x by transform function
        xNew = x + np.random.uniform(low=-0.055, high=0.055) * T
        if (0 <= xNew and xNew <= 100):
            yNew = aimFunction(xNew)
            if yNew - y < 0:
                x = xNew
            else:
                # metropolis principle
                p = math.exp(-(yNew - y) / T)
                r = np.random.uniform(low=0, high=1)
                if r < p:
                    x = xNew
        t += 1
        T = 1000 / (1 + t) #降温函数，也可使用 T=0.9T
    print(x, aimFunction(x))
    # 39.78060332087924 -32150.24487975278
```

**例 9.9** 使用模拟退火算法解决 TSP 问题

使用 sko 中提供的模拟退火算法接口解一个 TSP 问题的代码如下：

```python
from sko.SA import SA_TSP
sa_tsp = SA_TSP(func=cal_total_distance, x0=range(num_points), T_max=800, T_min=1, L=1000)
best_points, best_distance = sa_tsp.run()
print(best_points, best_distance, cal_total_distance(best_points))
fig, ax = plt.subplots(1, 2)
best_points_ = np.concatenate([best_points, [best_points[0]]])
best_points_coordinate = points_coordinate[best_points_, :]
ax[0].plot(sa_tsp.best_y_history)
ax[0].set_xlabel("Iteration")
ax[0].set_ylabel("Distance")
ax[1].plot(best_points_coordinate[:, 0], best_points_coordinate[:, 1], marker='o', markerfacecolor='b', color='c', linestyle='-')
ax[1].set_xlabel("Longitude")
ax[1].set_ylabel("Latitude")
plt.show()
```

代码修改如下：
```python

import numpy as np
from scipy import spatial
import matplotlib.pyplot as plt
from sko.SA import SA_TSP

# 生成随机坐标点
num_points = 20
points_coordinate = np.random.rand(num_points, 2)

# 计算距离矩阵
distance_matrix = spatial.distance.cdist(points_coordinate, points_coordinate, metric='euclidean')

def cal_total_distance(routine):
    '''The objective function. input routine, return total distance.'''
    num_points, = routine.shape
    return sum([distance_matrix[routine[i % num_points], routine[(i + 1) % num_points]] for i in range(num_points)])

# 初始化SA算法
sa_tsp = SA_TSP(func=cal_total_distance, x0=list(range(num_points)), T_max=800, T_min=1, L=1000)

# 运行SA算法
best_points, best_distance = sa_tsp.run()
print('best_points:', best_points, 'best_distance:', best_distance, 'cal_total_distance:', cal_total_distance(best_points))

# 绘制结果
fig, ax = plt.subplots(1, 2, figsize=(14, 6))
best_points_ = np.concatenate([best_points, [best_points[0]]])
best_points_coordinate = points_coordinate[best_points_, :]
ax[0].plot(sa_tsp.best_y_history)
ax[0].set_xlabel("Iteration")
ax[0].set_ylabel("Distance")
ax[0].set_title("Best Distance per Iteration")

ax[1].plot(best_points_coordinate[:, 0], best_points_coordinate[:, 1], marker='o', markerfacecolor='b', color='c', linestyle='-')
ax[1].set_xlabel("X Coordinate")
ax[1].set_ylabel("Y Coordinate")
ax[1].set_title("Optimal Route")

plt.tight_layout()
plt.show()

```


得到结果如图

![](https://github.com/SunXiaoXiang/intro-mathmodel/blob/main/img/13.png)
## 使用scikit-opt实现智能优化

智能优化算法受到人类智能、生物群体社会性或自然现象规律的启发，主要包括以下几种类型：

- **进化类算法**：
  - *遗传算法*：模仿自然界生物进化机制。
  - *差分进化算法*：通过群体个体间的合作与竞争来优化搜索。
  - *免疫算法*：模拟生物免疫系统学习和认知功能。

- **群体智能算法**：
  - *蚁群算法*：模拟蚂蚁集体寻径行为。
  - *粒子群算法*：模拟鸟群和鱼群群体行为。

除了以上常见的算法外，还有许多其他群体智能优化算法，例如：萤火虫算法、布谷鸟算法、蝙蝠算法、狼群算法、烟花算法、合同网协议算法等等。

- *模拟退火算法*：源于固体物质退火过程。
- *禁忌搜索算法*：模拟人类智力记忆过程。
- *神经网络算法*：模拟动物神经网络行为特征。

### 5.5.2 Scikit-opt 使用方法简介
Scikit-opt 封装了 7 种启发式算法，分别是差分进化算法、遗传算法、粒子群算法、模拟退火算法、蚁群算法、鱼群算法和免疫优化算法。

在探索智能优化算法之前，首先我们需要先安装 scikit-opt 库。
```bash
pip install scikit-opt
```
接下来我们来学习如何利用 Scikit-opt 库实现上述的七种算法，下面是一些简单的案例

#### 5.5.2.1 差分进化算法

**例 9.10** 解下面的优化问题：
$$
\begin{align}
\text{minimize}~&f(x_{1}, x_{2}, x_{3}) = x_{1}^{2} + x_{2}^{2} + x_{3}^{2}\\
\text{s.t.}~&x_{1}x_{2} \geqslant 1\\
&x_{1}x_{2} \leqslant 5\\
&x_{2} + x_{3} = 1\\
&0 \leqslant x_{1}, x_{2}, x_{3} \leqslant 5
\end{align} \tag{5.5.1}
$$

```python
from sko.DE import DE
de = DE(func=obj_func, n_dim=3, size_pop=50, max_iter=800, lb=[0, 0, 0], ub=[5, 5, 5],
         constraint_eq=constraint_eq, constraint_ueq=constraint_ueq)
best_x, best_y = de.run()
print('best_x:', best_x, '\n', 'best_y:', best_y)
```

完整代码如下：
```python
import numpy as np
from sko.DE import DE

def obj_func(x):
    return x[0]**2 + x[1]**2 + x[2]**2

constraint_eq = [
    lambda x: 1 - x[1] - x[2]
]

constraint_ueq = [
    lambda x: 1 - x[0] * x[1],
    lambda x: x[0] * x[1] - 5
]

lb = [0, 0, 0]
ub = [5, 5, 5]

de = DE(func=obj_func, n_dim=3, size_pop=50, max_iter=800, lb=lb, ub=ub, constraint_eq=constraint_eq, constraint_ueq=constraint_ueq)

best_x, best_y = de.run()

print('best_x:', best_x, '\n', 'best_y:', best_y)
```
#### 5.5.2.2 遗传算法

**例 9.11** 解下面的优化问题：
$$
\text{minimize}~f(x_{1}, x_{2}) = 0.5 + \frac{\sin^{2}\Big(x_{1}^{2} + x_{2}^{2}\Big) - 0.5}{\Big(1 + 0.001(x_{1}^{2} + x_{2}^{2})\Big)^{2}} \tag{5.5.3}
$$

```python
from sko.GA import GA

def schaffer(p):
    '''
    这个函数有很多局部最小值，具有强烈的震荡
    全局最小值在 (0,0) 处，值为 0
    '''
    x1, x2 = p
    x = np.square(x1) + np.square(x2)
    return 0.5 + (np.square(np.sin(x)) - 0.5) / np.square(1 + 0.001 * x) 

ga = GA(func=schaffer, n_dim=2, size_pop=50, max_iter=800, prob_mut=0.001, lb=[-1, -1], ub=[1, 1], precision=1e-7)
best_x, best_y = ga.run()
print('best_x:', best_x, '\n', 'best_y:', best_y)

import pandas as pd
import matplotlib.pyplot as plt
 
Y_history = pd.DataFrame(ga.all_history_Y)
fig, ax = plt.subplots(2, 1)
ax[0].plot(Y_history.index, Y_history.values, '.', color='red')
Y_history.min(axis=1).cummin().plot(kind='line')
plt.show()
```

![](https://github.com/SunXiaoXiang/intro-mathmodel/blob/main/img/14.png)

#### 5.5.2.3 粒子群算法
**例 9.12** 解下面的优化问题：

$$
\text{minimize}~f(x_{1}, x_{2}, x_{3}) = x_{1}^{2} + (x_{2} - 0.05)^{2} + x_{3}^{2} \tag{5.5.2}
$$

```python
def demo_func(x):
    x1, x2, x3 = x
    return x1 ** 2 + (x2 - 0.05) ** 2 + x3 ** 2
 
from sko.PSO import PSO
pso = PSO(func=demo_func, n_dim=3, pop=40, max_iter=150, lb=[0, -1, 0.5], ub=[1, 1, 1], w=0.8, c1=0.5, c2=0.5)
pso.run()
print('best_x is ', pso.gbest_x, 'best_y is', pso.gbest_y)
 
import matplotlib.pyplot as plt
 
plt.plot(pso.gbest_y_hist)
plt.show()
```
代码执行报错“TypeError: PSO.__init__() got an unexpected keyword argument 'n_dim'”，尝试修改，未果，todo。

#### 5.5.2.4. 模拟退火算法
**例 9.13** 解下面的优化问题：

```python
from sko.SA import SA
sa = SA(func=demo_func, x0=[1, 1, 1], T_max=1, T_min=1e-9, L=300, max_stay_counter=150)
best_x, best_y = sa.run()
print('best_x:', best_x, 'best_y', best_y)
#best_x: [6.05945123e-06 4.99956252e-02 1.61722483e-05] best_y 3.1739745457497195e-10
```

> scikit-opt 还提供了三种模拟退火流派: Fast, Boltzmann 和 Cauchy.

#### 5.5.2.5.蚁群算法
**例 9.14** 解决TSP问题：

```python
from sko.ACA import ACA_TSP
aca = ACA_TSP(func=cal_total_distance, n_dim=num_points,
              size_pop=50, max_iter=200,
              distance_matrix=distance_matrix)
best_x, best_y = aca.run()
```

![](./attachments/Pasted%20image%2020240513114945.png)
<center>图9.18 优化结果</center>

#### 5.5.2.6. 免疫优化算法
**例 9.15** 解决TSP问题：

```python
from sko.IA import IA_TSP
ia_tsp = IA_TSP(func=cal_total_distance, n_dim=num_points, size_pop=500, max_iter=800,
                prob_mut=0.2,
                T=0.7, alpha=0.95)
best_points, best_distance = ia_tsp.run()
print('best routine:', best_points, 'best_distance:', best_distance)
```

代码直接执行并不能输出图形，尝试修改如下：
```python
import numpy as np
from scipy import spatial
from sko.IA import IA_TSP
import matplotlib.pyplot as plt

# 生成随机坐标点
num_points = 20
points_coordinate = np.random.rand(num_points, 2)

# 计算距离矩阵
distance_matrix = spatial.distance.cdist(points_coordinate, points_coordinate, metric='euclidean')

def cal_total_distance(routine):
    '''The objective function. input routine, return total distance.'''
    num_points, = routine.shape
    return sum([distance_matrix[routine[i % num_points], routine[(i + 1) % num_points]] for i in range(num_points)])

# 初始化IA_TSP算法
ia_tsp = IA_TSP(func=cal_total_distance, n_dim=num_points, size_pop=500, max_iter=800,
                prob_mut=0.2, T=0.7, alpha=0.95)

# 运行IA_TSP算法
best_points, best_distance = ia_tsp.run()
print('best routine:', best_points, 'best_distance:', best_distance)

# 绘制结果
fig, ax = plt.subplots(1, 2, figsize=(14, 6))
best_points_ = np.concatenate([best_points, [best_points[0]]])
best_points_coordinate = points_coordinate[best_points_, :]
ax[0].plot(best_points_coordinate[:, 0], best_points_coordinate[:, 1], 'o-r')
ax[0].set_title('Optimal Route')
ax[0].set_xlabel('X Coordinate')
ax[0].set_ylabel('Y Coordinate')

ax[1].plot(ia_tsp.best_y_history)
ax[1].set_title('Best Distance per Generation')
ax[1].set_xlabel('Generation')
ax[1].set_ylabel('Distance')

plt.tight_layout()
plt.show()
```

![](https://github.com/SunXiaoXiang/intro-mathmodel/blob/main/img/15.png)

<center>图9.19 优化结果</center>

#### 5.5.2.7. 人工鱼群算法
**例 9.16** 解下面的优化问题：
$$
\text{minimize}~f(x_{1}, x_{2}) = \frac{1}{x_{1}^{2}} + x_{1}^{2} + \frac{1}{x_{2}^{2}} + x_{2}^{2} \tag{5.5.4}
$$

```python
from sko.AFSA import AFSA

def func(x):
    x1, x2 = x
    return 1 / x1 ** 2 + x1 ** 2 + 1 / x2 ** 2 + x2 ** 2

afsa = AFSA(func, n_dim=2, size_pop=50, max_iter=300,
            max_try_num=100, step=0.5, visual=0.3,
            q=0.98, delta=0.5)
best_x, best_y = afsa.run()
print(best_x, best_y)
```

