from ase import units
from ase.io import read,write
from ase.io.lammpsdata import write_lammps_data
import numpy as np


init_conf = read('MgO.POSCAR')
cell0 = init_conf.get_cell()
origin = np.array([0.0, 0.0, 0.0]) 

#supercell = init_conf*(10,10,75)
#write('supercell.xyz',supercell)
#filename='data.lmp'
#with open (filename,'w') as f:
#    write_lammps_data(f,supercell) 
#positions = supercell.get_positions()
#supercell = read('data.lmp', format='lammps-data')
supercell = read('model.xyz')
positions = supercell.get_positions()

# 将笛卡尔坐标转换为相对于原胞的分数坐标
scaled = np.dot(positions - origin, np.linalg.inv(cell0))

rounded_scaled = np.around(scaled, decimals=8) # 先用 around 函数处理掉由于浮点数计算产生的微小误差。

replication_indices = np.floor(rounded_scaled).astype(int)

# 原胞当中原子编号
num_atoms_per_unit_cell = init_conf.get_global_number_of_atoms()
atom_index_in_unit_cell = np.arange(len(supercell)) % num_atoms_per_unit_cell
atom_index_in_unit_cell += 1

# 原子质量
masses = supercell.get_masses()


replication_indices = np.column_stack((replication_indices,atom_index_in_unit_cell,masses))
filename = 'periodicity.dat'
with open(filename,'w') as f:
    f.write(f"{len(replication_indices)}\n")
    for row in replication_indices:
        f.write("{:d}\t{:d}\t{:d}\t{:d}\t{:.3f}\n".format(
            int(row[0]), int(row[1]), int(row[2]), int(row[3]), row[4]))

print(f"文件 '{filename}' 已成功生成。")
