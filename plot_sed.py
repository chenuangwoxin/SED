import numpy as np
import matplotlib.pyplot as plt

# ==========================================
# 1. 字体大小配置区域
# ==========================================
FONT_SIZE_LABEL = 19      # XY轴标签字体大小
FONT_SIZE_TICK = 19       # 刻度数字(坐标轴数值)字体大小
FONT_SIZE_CBAR_TICK = 19  # 颜色条刻度字体大小

# 全局字体设置
plt.rcParams['font.family'] = 'Times New Roman' 
# ==========================================

# 2. 读取数据
file = r'dispersion_SED_graphene.dat'
try:
    data = np.loadtxt(file)
except FileNotFoundError:
    print(f"Error: File '{file}' not found.")
    exit(1)


wavevector = data[:, 0]
frequency = data[:, 1]
sed = np.abs(data[:, 2])

# 3. 筛选数据
mask = frequency <= 30
x_filtered = wavevector[mask]
y_filtered = frequency[mask]
z_filtered = sed[mask]

# 4. 创建网格数据
x_unique = np.unique(x_filtered)
y_unique = np.unique(y_filtered)
X, Y = np.meshgrid(x_unique, y_unique)

# 初始化 Z 矩阵
Z = np.full(X.shape, np.nan)

# 填充数据
# 注意：如果数据量巨大，这里建议使用 scipy.interpolate.griddata
for i in range(len(x_filtered)):
    # 查找当前点在网格中的索引
    x_indices = np.where(x_unique == x_filtered[i])[0]
    y_indices = np.where(y_unique == y_filtered[i])[0]
    
    if x_indices.size > 0 and y_indices.size > 0:
        Z[y_indices[0], x_indices[0]] = z_filtered[i]

# 5. 设置绘图参数
# 使用 nanmin/nanmax 防止 Z 中有空值导致报错
min_z = np.nanmin(Z)
max_z = np.nanmax(Z)
levels = np.linspace(min_z, max_z, 60)

# 创建整数刻度 (如果范围太小导致为空，则回退到默认)
integer_ticks = []
if not np.isnan(min_z) and not np.isnan(max_z):
    for i in range(int(min_z), int(max_z) + 1, 1):
        integer_ticks.append(i)

# ==========================================
# 6. 绘图 (修正核心区域)
# ==========================================
fig, ax = plt.subplots(figsize=(4, 6))

# 绘制等高线
contour = ax.contourf(X, Y, Z, levels=levels, cmap='viridis')

# --- 修正坐标轴标签设置 ---

# 设置 X 轴标签
ax.set_xlabel("Wavevector", fontsize=FONT_SIZE_LABEL)

# 设置 Y 轴标签
ax.set_ylabel("Frequency", fontsize=FONT_SIZE_LABEL)

# 设置 Y 轴刻度字体大小
ax.tick_params(axis='y', labelsize=FONT_SIZE_TICK)

# --- 修正自定义 X 轴刻度 (Γ -> X) ---
# 1. 设定刻度位置：只显示起点和终点
ax.set_xticks([x_unique[0], x_unique[-1]])
# 2. 设定刻度文本：替换为 Γ 和 X
ax.set_xticklabels(['Γ', 'X'], fontsize=FONT_SIZE_TICK)

# 添加颜色条
cbar = fig.colorbar(contour, ax=ax)

# 设置颜色条刻度 (如果 integer_ticks 有内容则使用，否则用默认)
if integer_ticks:
    cbar.set_ticks(integer_ticks)

cbar.ax.tick_params(labelsize=FONT_SIZE_CBAR_TICK) 

# 调整布局并保存
plt.tight_layout()
plt.savefig('permittivity_plot.png', dpi=300)
plt.show()