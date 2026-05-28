import sys
import os

# Beam patch test parameters
L = 10.0        # Beam length
E = 1.0e6       # Young's modulus
nu = 0.3        # Poisson's ratio
A = 4.0         # Cross-sectional area
Ip = 0.917      # Polar moment of inertia (J)
Iy = 0.4585     # Second moment of area about local y'-axis
Iz = 0.4585     # Second moment of area about local z'-axis
# Local y'-axis direction (beam lies on x-axis)
# (0,0,-1): local y' = negative global z, local z' = positive global y
n1, n2, n3 = 0, 0, -1

PATH = 'convergence rate data'

def printHeadingLine(n, f):
    print('Beam convergence test, n = %d' % n, file=f)

def printControlLine(n, f):
    print('%d  1  1  1' % (n + 1), file=f)  # NUMNP=n+1, NUMEG=1, NLCASE=1, MODEX=1

def printNodalPointDataLines(n, f):
    for i in range(n + 1):
        x = L * i / n
        if i == 0:
            # 节点 1: 悬臂梁固支 (约束 u, v, w, rx, ry, rz)
            # 输出格式: 节点号 6个约束标志 X Y Z
            print('%-5d 1  1  1  1  1  1  %f  0.0  0.0' % (i + 1, x), file=f)
        else:
            # 内部和端部节点: 自由
            print('%-5d 0  0  0  0  0  0  %f  0.0  0.0' % (i + 1, x), file=f)

def printLoadDataLines(n, f):
    q = -10.0   
    P = -50.0   
    M0 = 100.0  
    
    h = L / n   
    
    num_loads = (n - 1) + 2
    print('1  %d' % num_loads, file=f)
    
    # 【修改点】循环只到 n，完美避开自由端节点 n+1
    for i in range(2, n):
        print('%-5d  2   %f' % (i, q * h), file=f)
        
    # 节点 n 是靠近自由端的倒数第二个节点，它分担半个单元的均布荷载
    if n > 1:
        print('%-5d  2   %f' % (n, q * h), file=f)
    
    # 自由端节点 (n + 1)：仅在这里集中处理
    Fy_tip = (q * h / 2.0) + P
    Mz_tip = (-q * (h**2) / 12.0) + M0
    print('%-5d  2   %f' % (n + 1, Fy_tip), file=f)
    print('%-5d  6   %f' % (n + 1, Mz_tip), file=f)


def printElementDataLines(n, f):
    # Element type 5 (Beam), n elements, 1 material set
    print('%d   %d   1' % (5, n), file=f)
    # Material: nset E nu Area Ip Iz Iy n1 n2 n3
    print('1   %f  %f  %f  %f  %f  %f  %d  %d  %d' % (E, nu, A, Ip, Iz, Iy, n1, n2, n3), file=f)
    # Elements
    for i in range(n):
        print('%-5d %5d  %5d  1' % (i + 1, i + 1, i + 2), file=f)

def run(n):
    if not os.path.exists(PATH):
        os.mkdir(PATH)
    filepath = os.path.join(PATH, '%d.dat' % n)
    with open(filepath, 'w') as f:
        printHeadingLine(n, f)
        print(file=f)
        printControlLine(n, f)
        print(file=f)
        printNodalPointDataLines(n, f)
        print(file=f)
        printLoadDataLines(n, f)
        print(file=f)
        printElementDataLines(n, f)
        print(file=f)
    print('Generated: %s' % filepath)

def main():
    ns = []
    ns += range(1, 33)
    ns += [64, 128]
    ns = sorted(set(ns))
    for n in ns:
        run(n)

if __name__ == '__main__':
    main()
