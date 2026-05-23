%% 1. 定义符号变量（关键区分！）
syms xi eta real   % 自然坐标（对它们求偏导）
syms x1 x2 x3 x4 y1 y2 y3 y4 real  % 节点坐标（保留，不求导）
syms A real%单元面积
syms E nu real%材料参数
%% 2. T3等参元形函数 Ni(xi,eta)
p1 = [-1, -1];  % 节点 1
p2 = [ 1, -1];  % 节点 2
p3 = [-1,  1];  % 节点 3
p  = [xi, eta]; % 单元内任意点 P
% 总面积 A (1->2->3)
Area  = 0.5 * det([1, p1; 
                1, p2; 
                1, p3]);
% 子面积 A1 (P->2->3) -> 对应 N1
A1 = 0.5 * det([1, p; 
                1, p2; 
                1, p3]);
% 子面积 A2 (P->3->1) -> 对应 N2
A2 = 0.5 * det([1, p; 
                1, p3; 
                1, p1]);
% 子面积 A3 (P->1->2) -> 对应 N3
A3 = 0.5 * det([1, p; 
                1, p1; 
                1, p2]);
N1 = simplify(A1 / Area);
N2 = simplify(A2 / Area);
N3 = simplify(A3 / Area);      

% 拼成形函数向量
N = [N1, N2, N3];

%% 3. 构造总体坐标 x, y（你要的 x = sum(Ni*xi)）
x = N1*x1 + N2*x2 + N3*x3;
y = N1*y1 + N2*y2 + N3*y3;

%% 4. 计算雅可比矩阵 J = [dx/dxi, dy/dxi; dx/deta, dy/deta]
% 如何得到的雅可比矩阵 dN/dxi = \frac{\partial N}{\partial x} \frac{\partial x}{\partial xi} + \frac{\partial N}{\partial y} \frac{\partialy}{\partial xi}
% 由此得到了dx/dxi = \frac{\partial x}{\partial xi},dy/dxi = \frac{\partialy}{\partial xi}
% 雅可比矩阵的逆矩阵 inv(J) = [dxi/dx, deta/dx; dxi/dy, deta/dy]
% 对自然坐标求偏导，保留x_i,y_i
J = [diff(x,xi)  diff(y,xi)
     diff(x,eta)  diff(y,eta)];

%% 5. 化简并显示雅可比矩阵
J = simplify(J);

%% 6. 可选：计算雅可比行列式 det(J)
detJ = det(J);
detJ = simplify(detJ);

%% 7. 计算雅可比行列式的逆矩阵 J_inv
J_inv = inv(J);
old = x1*y2 - x2*y1 - x1*y3 + x3*y1 + x2*y3 - x3*y2;
new = 2*A;
% 对你的【逆雅可比矩阵】执行替换
invJ_new = subs(J_inv, old, new);  % 替换
J_inv = simplify(invJ_new);  % 自动约分 2/2=1
%B_J = [J 
%% 8. 应变矩阵 = 逆矩阵 * 形函数求导矩阵，材料本构矩阵
% 逆矩阵的计算
B_j = [J_inv(1,1)   J_inv(1,2)  0   0
        0   0   J_inv(2,1)  J_inv(2,2)
        J_inv(2,1)  J_inv(2,2)  J_inv(1,1)   J_inv(1,2)];
factor_term_bj = 1/A;
B_j_simplified = A * B_j;
% 形函数求导矩阵的计算
B_s = [diff(N1,xi)  0   diff(N2,xi) 0 diff(N3,xi) 0
       diff(N1,eta)  0   diff(N2,eta) 0 diff(N3,eta) 0
       0    diff(N1,xi)  0   diff(N2,xi) 0 diff(N3,xi)
       0    diff(N1,eta)  0   diff(N2,eta) 0 diff(N3,eta)];
factor_term_bs = 1/2;
B_s_simplified = 2 * B_s;
% 材料本构矩阵 先把公因式提出来，这样方便定义公因式 没有公因式的材料矩阵定义为D_simplified
syms va real
factor_term_d = E/(1-nu^2);
D_simplified = [1  nu  0
                nu  1   0
                0   0   (1-nu)/2];
D_simplified = subs(D_simplified,(1-nu)/2, va);           
D = factor_term_d * D_simplified;
%% 9. 计算得到单元刚度矩阵(使用D_simplified，默认提出材料矩阵的公因式)
syms x32 y23 x13 y31 x21 y12 real %替换应变矩阵中的坐标差
Be_simplified = B_j_simplified * B_s_simplified;
Be_simplified = subs(Be_simplified, x3 - x2, x32);
Be_simplified = subs(Be_simplified, y2 - y3, y23);
Be_simplified = subs(Be_simplified, x1 - x3, x13);
Be_simplified = subs(Be_simplified, y3 - y1, y31);
Be_simplified = subs(Be_simplified, x2 - x1, x21);
Be_simplified = subs(Be_simplified, y1 - y2, y12);
%引入高斯积分得到刚度矩阵，同时把factorterm乘在一起
Ke_simplified = transpose(Be_simplified) * D_simplified * Be_simplified;
Ke_simplified = simplify(Ke_simplified)
factor_term = factor_term_bs^2 * factor_term_d * factor_term_bj^2 * A
%% 10. 由此可以得到单元刚度矩阵的每一元素，对应代码中的ke，并自动的生成cpp代码
N = 6; % 矩阵维数
count = 0; % C++ 一维数组的索引，从 0 开始

fprintf('// MATLAB 自动生成的 C++ 上三角一维数组赋值代码(2d)：\n');
% 按列循环：从第 0 列到第 5 列（对应 C++ 索引，MATLAB 中是 1 到 6）
for j = 1:N
    % 从对角线元素开始 (j, j)，一路向上扫描到第一行 (1, j)
    for i = j:-1:1
        % 提取当前符号元素
        element = Ke_simplified(i, j);
        
        % 1. 先用 ccode 把该元素转为 C++ 表达式字符串
        element_code = ccode(element);
        
        % 2. 清理 ccode 自动生成的 "t0 = " 这种前缀和分号，只保留核心公式
        % ccode 返回的通常是 '  t0 = x*x;\n'，我们需要去掉 '  t0 = ' 和 ';\n'
        element_code = regexprep(element_code, '^\s*t\d+\s*=\s*', ''); % 去掉左边 t0 = 
        element_code = regexprep(element_code, ';\s*$', '');         % 去掉右边分号
        
        % 自动将 (nu+va) 替换为 (1+nu)*0.5
        % 注意：MATLAB 的 ccode 可能会生成 nu+va 或者 va+nu，我们把两种可能都替换掉
        element_code = strrep(element_code, 'nu+va', '(1+nu)*0.5');
        element_code = strrep(element_code, 'va+nu', '(1+nu)*0.5');
        
        % 3. 打印成你想要的 ke[count] = ... 格式
        fprintf('ke[%d] = coef * (%s);\n', count, element_code);
        
        % 计数器自增
        count = count + 1;
    end
end
%% 11. Convert2dTo3d 将坐标从二维映射到三维
syms i1 i2 i3 j1 j2 j3 real
% 转换矩阵T
T = [i1 i2 i3 0 0 0 0 0 0 
    j1 j2 j3 0 0 0 0 0 0 
    0 0 0 i1 i2 i3 0 0 0 
    0 0 0 j1 j2 j3 0 0 0 
    0 0 0 0 0 0 i1 i2 i3
    0 0 0 0 0 0 j1 j2 j3];

% 使用符号来表示Ke_syms
N = 6;
% 1. 创建一个 6x6 的全零符号矩阵
Ke_syms = sym(zeros(N, N));
% 2. 创建 21 个一维符号变量 ke_0 到 ke_20 
% (注：MATLAB 变量名不能有中括号，这里先用下划线，打印时再处理成 C++ 的 ke[i])
ke = sym('ke_', [1, 21]); 
count = 1; % MATLAB 索引从 1 开始
% 3. 按照你之前【按列扫描上三角，由对角线向上】的完全相同顺序填装矩阵
for j = 1:N
    for i = j:-1:1
        % 填充上三角部分
        Ke_syms(i, j) = ke(count);
        % 利用对称性，同时填充下三角部分
        Ke_syms(j, i) = ke(count);
        
        count = count + 1;
    end
end
% 4. 打印验证生成的矩阵结构
%disp(Ke_syms);
Ke_3d_simplified_syms = transpose(T) * Ke_syms * T;

% 生成Matrix元素
N = 9;
matrix_count = 0; % C++ Matrix 一维数组索引，从 0 开始
fprintf('\n// MATLAB 自动生成的 C++ 三维刚度一维数组 Matrix (3d):\n');
% 按列循环 (从 1 到 9)
for j = 1:N
    % 从对角元开始 (j, j)，一路向上扫描到第一行 (1, j)
    for i = j:-1:1
        element = Ke_3d_simplified_syms(i, j);
        
        % 转换为普通字符串表达式
        char_expr = char(element);
        
        % --- 【开始进行 C++ 规范化字符串替换处理】 ---
        
        % 1. 替换二维刚度矩阵索引：ke_1 -> ke[0], ke_2 -> ke[1] ...
        % 使用循环或正则将 ke_X 替换为 ke[X-1]
        for k = 21:-1:1
            old_str = sprintf('ke_%d', k);
            new_str = sprintf('ke[%d]', k-1);
            char_expr = strrep(char_expr, old_str, new_str);
        end
        
        % 2. 替换方向余弦向量索引：i1->i[0], i2->i[1], i3->i[2] 
        char_expr = strrep(char_expr, 'i1', 'i[0]');
        char_expr = strrep(char_expr, 'i2', 'i[1]');
        char_expr = strrep(char_expr, 'i3', 'i[2]');
        char_expr = strrep(char_expr, 'j1', 'j[0]');
        char_expr = strrep(char_expr, 'j2', 'j[1]');
        char_expr = strrep(char_expr, 'j3', 'j[2]');
        
        % 3. 彻底干掉平方项：展开 i[0]^2 -> i[0]*i[0] 
        % 匹配形如 i[x]^2 或 j[x]^2 形式并替换
        char_expr = regexprep(char_expr, 'i\[(\d+)\]\^2', 'i[$1]*i[$1]');
        char_expr = regexprep(char_expr, 'j\[(\d+)\]\^2', 'j[$1]*j[$1]');
        
        % --- 【处理结束，输出标准 C++ 赋值代码】 ---
        fprintf('Matrix[%d] = %s;\n', matrix_count, char_expr);
        
        matrix_count = matrix_count + 1;
    end
end

%% 12. 计算单元应力
%求解出单元三维节点位移d，转换成2维节点位移
syms d1 d2 d3 d4 d5 d6 d7 d8 d9 real
d_3d = [d1 d2 d3 d4 d5 d6 d7 d8 d9]';
d_2d = T * d_3d;
%输出2维单元应力symbol符号计算代码
fprintf('\n//输出2维单元应力symbol符号计算代码\n');
for i = 1:6
    % 提取当前符号元素
    element = d_2d(i);

    % 转换为普通字符串表达式
    char_expr = char(element);
    
    for k = 9:-1:1
            old_str = sprintf('d%d', k);
            new_str = sprintf('d[%d]', k-1);
            char_expr = strrep(char_expr, old_str, new_str);
    end

     % 2. 替换方向余弦向量索引：i1->i[0], i2->i[1], i3->i[2] 
        char_expr = strrep(char_expr, 'i1', 'i[0]');
        char_expr = strrep(char_expr, 'i2', 'i[1]');
        char_expr = strrep(char_expr, 'i3', 'i[2]');
        char_expr = strrep(char_expr, 'j1', 'j[0]');
        char_expr = strrep(char_expr, 'j2', 'j[1]');
        char_expr = strrep(char_expr, 'j3', 'j[2]');

    % --- 【处理结束，输出标准 C++ 赋值代码】 ---
    fprintf('%s,\n',char_expr);
end
% 位移向量-应变矩阵-应力矩阵
syms de1 de2 de3 de4 de5 de6 real
de = [de1 de2 de3 de4 de5 de6]';
D_simplified = [1  nu  0
                nu  1   0
                0   0   (1-nu)/2];
factor_term_stress = factor_term_d * factor_term_bj * factor_term_bs
B_j_simplified = subs(B_j_simplified, x3 - x2, x32);
B_j_simplified = subs(B_j_simplified, y2 - y3, y23);
B_j_simplified = subs(B_j_simplified, x1 - x3, x13);
B_j_simplified = subs(B_j_simplified, y3 - y1, y31);
B_j_simplified = subs(B_j_simplified, x2 - x1, x21);
B_j_simplified = subs(B_j_simplified, y1 - y2, y12);
stress_syms = D_simplified * B_j_simplified * B_s_simplified * de;
stress_syms = simplify(stress_syms);
%输出单元stress应力的symbol公式代码
fprintf('\n//输出单元stress应力的symbol公式代码\n');
stress_count = 0;
for i = 1:3
    element = stress_syms(i);
    % 转换为普通字符串表达式
    char_expr = char(element);
    
    for k = 6:-1:1
        old_str = sprintf('de%d', k);
        new_str = sprintf('de[%d]', k-1);
        char_expr = strrep(char_expr, old_str, new_str);
    end
    
    char_expr = strrep(char_expr, '/2', '*0.5');
    
    % --- 【处理结束，输出标准 C++ 赋值代码】 ---
    fprintf('stress[%d] = coef * %s;\n',stress_count,char_expr);
    
    stress_count = stress_count + 1;
end
