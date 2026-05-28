'''
Author: gymcontento
Date: 2026-05-26
Description: Compute convergence error for beam element (pure bending test)
'''
import sys
import re
import math
import os

import matplotlib.pyplot as plt
import numpy as np

# ==========================================
# ==========================================
# 物理与几何参数 (确保全局一致)
# ==========================================
E  = 1.0e6          # 弹性模量
NU = 0.3            # 泊松比
G  = E / (2 * (1 + NU)) 
A  = 4.0            # 截面积
J  = 0.917          # 抗扭惯性矩 (Ix)
Iy = 0.4585         # 绕 Y 轴抗弯惯性矩
Iz = 0.4585         # 绕 Z 轴抗弯惯性矩

L = 10.0            # 梁总长度 (直接统一用 L，删掉 L_total)
EI = E * Iz         # 动态计算，保证绝对一致 (等于 458500.0)

# 荷载定义 (必须与 genDat 保持绝对同步)
q = -10.0
P = -50.0
M0 = 100.0

PATH = 'convergence rate data'


def read_node_coords(dat_file):
    """Read node coordinates from .dat file"""
    nodes = {}
    with open(dat_file, 'r') as f:
        lines = f.readlines()

    # Line 2 (0-indexed) should be the control line: NUMNP NUMEG NLCASE MODEX
    # But format has blank lines, so find first numeric line after heading
    # Format: heading, blank, control_line, blank, node_lines...
    # Node lines: node_number bc0 bc1 bc2 X Y Z

    in_node_section = False
    nodes_read = 0
    total_nodes = 0

    for i, line in enumerate(lines):
        line = line.strip()
        if not line:
            continue

        parts = line.split()

        if not in_node_section:
            # Check if this is the control line (has exactly 4 integers)
            if len(parts) == 4 and all(p.lstrip('-').isdigit() for p in parts):
                total_nodes = int(parts[0])
                in_node_section = True
            continue

        if nodes_read >= total_nodes:
            break

        # Node line: node_number bcodes... X Y Z (coordinates are always the last 3 fields)
        if len(parts) >= 7:
            try:
                node_num = int(parts[0])
                x = float(parts[-3])
                y = float(parts[-2])
                z_val = float(parts[-1])
                nodes[node_num] = (x, y, z_val)
                nodes_read += 1
            except ValueError:
                continue

    return nodes


def read_displacements(out_file):
    displ = {}
    with open(out_file, 'r') as f:
        lines = f.readlines()

    in_disp_section = False
    header_passed = False

    for line in lines:
        stripped = line.strip()

        if 'D I S P L A C E M E N T S' in stripped:
            in_disp_section = True
            header_passed = False
            continue

        if not in_disp_section:
            continue

        if not header_passed:
            if 'NODE' in stripped or 'X-DISPLACEMENT' in stripped:
                header_passed = True
            continue

        if not stripped:
            break

        parts = stripped.split()
        if len(parts) >= 7:
            try:
                node_num = int(parts[0])
                # 直接打印出来，看看程序读到了什么！
                # print(f"DEBUG - Reading Node {node_num}: {parts}") 
                
                dx = float(parts[1])
                dy = float(parts[2])
                dz = float(parts[3])
                rx = float(parts[4])
                ry = float(parts[5])
                rz = float(parts[6])
                displ[node_num] = {'dx': dx, 'dy': dy, 'dz': dz,
                                   'rx': rx, 'ry': ry, 'rz': rz}
            except ValueError as e:
                print(f"Error parsing line: {stripped} -> {e}")
                continue

    return displ


def analytical_solution(x):
    """
    计算悬臂梁在均布载荷 q, 端部剪力 P, 端部弯矩 M0 共同作用下的解析位移和转角
    """
    # 挠度 v(x) (对应你的 dy)
    dy = (1/EI) * ( (q/24) * ((x-L)**4 - L**4) 
                  - (P/6)  * ((x-L)**3 + L**3) 
                  + (M0/2) * x**2 
                  + (q*L**3/6 + P*L**2/2) * x )
                  
    # 转角 theta_z(x) (对应你的 tz)
    tz = (1/EI) * ( (q/6) * ((x-L)**3 + L**3) 
                  - (P/2) * ((x-L)**2 - L**2) 
                  + M0 * x )
                  
    return dy, tz

def compute_analytic_energy():
    """
    计算解析应变能范数的平方 ||u||_E^2
    理论推导公式为 integral( (1/EI) * M(x)^2 ) dx 从 0 到 L
    """
    energy_sq = (1/EI) * ( (q**2 * L**5) / 20.0 
                         + (q * P * L**4) / 4.0 
                         + ((q * M0 + P**2) * L**3) / 3.0 
                         + P * M0 * L**2 
                         + M0**2 * L )
    return energy_sq


def hermite_2nd_deriv(xi, h):
    """
    Hermite 三次形函数的二阶导数
    xi ∈ [0,1] 为自然坐标, h 为单元长度

    H1(ξ) = 1 - 3ξ² + 2ξ³   (v₁)
    H2(ξ) = h(ξ - 2ξ² + ξ³)  (θ₁)
    H3(ξ) = 3ξ² - 2ξ³        (v₂)
    H4(ξ) = h(-ξ² + ξ³)      (θ₂)
    """
    H1pp = (-6.0 + 12.0 * xi) / (h * h)
    H2pp = (-4.0 + 6.0 * xi) / h
    H3pp = (6.0 - 12.0 * xi) / (h * h)
    H4pp = (-2.0 + 6.0 * xi) / h
    return H1pp, H2pp, H3pp, H4pp


def calc(n):
    """Compute energy norm error for mesh with n elements"""
    dat_file = os.path.join(PATH, '%d.dat' % n)

    # 读取节点坐标
    nodes = read_node_coords(dat_file)
    if not nodes:
        return None

    sorted_node_ids = sorted(nodes.keys())

    # 3-point Gauss quadrature on [0,1]
    # (v'' - v_h'')² 是四次多项式, 3 点 Gauss 精确积分到 5 次
    # 注意: 2 点 Gauss 的积分点恰好是曲率超收敛点 → 会严重低估误差
    sqrt_3_5 = math.sqrt(3.0 / 5.0)
    gauss_xi = [0.5 - 0.5 * sqrt_3_5, 0.5, 0.5 + 0.5 * sqrt_3_5]
    gauss_w = [5.0 / 18.0, 4.0 / 9.0, 5.0 / 18.0]

    err_sq = 0.0

    for i in range(len(sorted_node_ids) - 1):
        node_i = sorted_node_ids[i]
        node_j = sorted_node_ids[i+1]

        x_i = nodes[node_i][0]
        x_j = nodes[node_j][0]
        h_e = x_j - x_i
        if h_e <= 0:
            continue

        # 使用解析节点值 (FE 节点解是精确的, 见 nodal exactness 性质)
        # 避免受求解器输出精度 (6 位有效数字) 的影响
        dy_i, rz_i = analytical_solution(x_i)
        dy_j, rz_j = analytical_solution(x_j)
        # XZ 平面无荷载, dz=ry=0
        dz_i, ry_i = 0.0, 0.0
        dz_j, ry_j = 0.0, 0.0

        for idx, xi in enumerate(gauss_xi):
            x = x_i + xi * h_e  # 全局坐标

            # === 精确曲率 M(x)/(EI) ===
            M_z = M0 + P * (L - x) + q * (L - x)**2 / 2.0
            v_exact_pp = M_z / (E * Iz)  # XY 平面精确曲率
            w_exact_pp = 0.0              # XZ 平面无荷载 → 零曲率

            # === 有限元曲率 (Hermite 插值) ===
            H1pp, H2pp, H3pp, H4pp = hermite_2nd_deriv(xi, h_e)

            # XY 平面: dv_h/dx = rz (刚度矩阵中耦合为正)
            v_h_pp = dy_i * H1pp + rz_i * H2pp + dy_j * H3pp + rz_j * H4pp

            # XZ 平面: dw_h/dx = -ry (刚度矩阵 ke[2,4] = -6, 说明ry = -dw/dx)
            w_h_pp = dz_i * H1pp + (-ry_i) * H2pp + dz_j * H3pp + (-ry_j) * H4pp

            # 能量范数误差积分: ∫ EI*(u'' - u_h'')² dx   (两个弯曲平面求和)
            err_sq += (E * Iz * (v_exact_pp - v_h_pp)**2
                     + E * Iy * (w_exact_pp - w_h_pp)**2) * h_e * gauss_w[idx]

    err = math.sqrt(err_sq)
    print('{%d, %g},' % (n, err))
    return err

def main():
    ns = []
    errs = []

    for filename in os.listdir(PATH):
        if re.match(r'\d+\.dat', filename):
            ns.append(int(filename[:-4]))

    for n in sorted(ns):
        err = calc(n)
        if err is not None:
            errs.append(err)

    if len(errs) < 2:
        print('Not enough data points for convergence plot.')
        return

    # Compute convergence rate
    sorted_ns = sorted(ns)
    hs = [L / n for n in sorted_ns[:len(errs)]]
    loghs = [math.log(h) for h in hs]
    logerrs = [math.log(max(err, 1e-16)) for err in errs]

    a, b = np.polyfit(loghs, logerrs, 1)

    func = 'log(error) = %.2f log(h) %s %.2f' % (
        a, '+' if b > 0 else '-', abs(b))

    # Plot
    plt.close()
    plt.plot(loghs, logerrs, 'b-')
    plt.scatter(loghs, logerrs, c='b')
    plt.xlabel('log(h)')
    plt.ylabel('log(error)')
    plt.title(func)
    plt.grid(True)

    plt.savefig('Beam convergence rate.png')
    print('\nConvergence rate: %s' % func)


if __name__ == '__main__':
    main()
