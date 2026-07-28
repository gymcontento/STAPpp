/******************************
 * Author: gymcontento herry996341591@gmail.com
 * Date: 2026-05-27 12:48:33
 * LastEditors: gymcontento herry996341591@gmail.com
 * LastEditTime: 2026-06-18 00:50:15
 * FilePath: \STAPpp\src\cpp\H8.cpp
 * Description: 
 * 
 * Copyright (c) 2026 by ${git_name_email}, All Rights Reserved. 
 ******************************/
#include "H8.h"

CH8::CH8()
{
	NEN_ = 8;	// Each element has 8 nodes
	nodes_ = new CNode*[NEN_];
    
    ND_ = 24;   // Each node has 3 DOFs (x, y, z displacement), so 8 * 3 = 24
    LocationMatrix_ = new unsigned int[ND_];

	ElementMaterial_ = nullptr;

	for (int p = 0; p < 8; p++) {
		for (int i = 0; i < 6; i++) {
			m_States[p].stress_converged[i] = 0.0;
			m_States[p].stress_trial[i] = 0.0;
		}
		m_States[p].alpha_converged = 0.0;
		m_States[p].alpha_trial = 0.0;
	}
}

CH8::~CH8()
{
}

bool CH8::Read(ifstream &Input, CMaterial *MaterialSets, CNode *NodeList)
{
	unsigned int MSet;	// Material property set number
	unsigned int N1, N2, N3, N4, N5, N6, N7, N8;	// Node numbers

	Input >> N1 >> N2 >> N3 >> N4 >> N5 >> N6 >> N7 >> N8 >> MSet;
    ElementMaterial_ = dynamic_cast<CH8Material*>(MaterialSets) + MSet - 1;
	nodes_[0] = &NodeList[N1 - 1];
	nodes_[1] = &NodeList[N2 - 1];
	nodes_[2] = &NodeList[N3 - 1];
	nodes_[3] = &NodeList[N4 - 1];
	nodes_[4] = &NodeList[N5 - 1];
	nodes_[5] = &NodeList[N6 - 1];
	nodes_[6] = &NodeList[N7 - 1];
	nodes_[7] = &NodeList[N8 - 1];

    // 节点坐标已就位，一次性预计算所有 Gauss 点的几何量
    PrecomputeGeometry();

	return true;
}

void CH8::PrecomputeGeometry()
{
    double x[8], y[8], z[8];
    for (unsigned int i = 0; i < 8; i++)
    {
        x[i] = nodes_[i]->XYZ[0];
        y[i] = nodes_[i]->XYZ[1];
        z[i] = nodes_[i]->XYZ[2];
    }

    // 等参单元积分点位置 (2×2×2 Gauss-Legendre)
    const double xi8[8]   = { 0.577350269189626 , 0.577350269189626 ,-0.577350269189626 ,-0.577350269189626 , 0.577350269189626 ,0.577350269189626 ,-0.577350269189626 ,-0.577350269189626 };
    const double eta8[8]  = {-0.577350269189626 , 0.577350269189626 , 0.577350269189626 ,-0.577350269189626 ,-0.577350269189626 ,0.577350269189626 , 0.577350269189626 ,-0.577350269189626 };
    const double zeta8[8] = {-0.577350269189626 ,-0.577350269189626 ,-0.577350269189626 ,-0.577350269189626 , 0.577350269189626 ,0.577350269189626 , 0.577350269189626 , 0.577350269189626 };

    for (unsigned p = 0; p < 8; p++)
    {
        double xi = xi8[p];
        double eta = eta8[p];
        double zeta = zeta8[p];

        double gn[12];
        gn[0] = (1-eta)*(1-zeta) * 0.125;
        gn[1] = (1+eta)*(1-zeta) * 0.125;
        gn[2] = (1-eta)*(1+zeta) * 0.125;
        gn[3] = (1+eta)*(1+zeta) * 0.125;
        gn[4] = (1-xi)*(1-zeta) * 0.125;
        gn[5] = (1+xi)*(1-zeta) * 0.125;
        gn[6] = (1-xi)*(1+zeta) * 0.125;
        gn[7] = (1+xi)*(1+zeta) * 0.125;
        gn[8] = (1-eta)*(1-xi) * 0.125;
        gn[9] = (1+eta)*(1-xi) * 0.125;
        gn[10] = (1-eta)*(1+xi) * 0.125;
        gn[11] = (1+eta)*(1+xi) * 0.125;

        double J[9];
        J[0] = gn[0]*x[1] - gn[0]*x[0] + gn[1]*x[2] - gn[1]*x[3] - gn[2]*x[4] + gn[2]*x[5] + gn[3]*x[6] - gn[3]*x[7];
        J[1] = gn[0]*y[1] - gn[0]*y[0] + gn[1]*y[2] - gn[1]*y[3] - gn[2]*y[4] + gn[2]*y[5] + gn[3]*y[6] - gn[3]*y[7];
        J[2] = gn[0]*z[1] - gn[0]*z[0] + gn[1]*z[2] - gn[1]*z[3] - gn[2]*z[4] + gn[2]*z[5] + gn[3]*z[6] - gn[3]*z[7];
        J[3] = gn[4]*x[3] - gn[5]*x[1] - gn[4]*x[0] + gn[5]*x[2] - gn[6]*x[4] - gn[7]*x[5] + gn[6]*x[7] + gn[7]*x[6];
        J[4] = gn[4]*y[3] - gn[5]*y[1] - gn[4]*y[0] + gn[5]*y[2] - gn[6]*y[4] - gn[7]*y[5] + gn[6]*y[7] + gn[7]*y[6];
        J[5] = gn[4]*z[3] - gn[5]*z[1] - gn[4]*z[0] + gn[5]*z[2] - gn[6]*z[4] - gn[7]*z[5] + gn[6]*z[7] + gn[7]*z[6];
        J[6] = gn[8]*x[4] - gn[10]*x[1] - gn[8]*x[0] - gn[9]*x[3] - gn[11]*x[2] + gn[10]*x[5] + gn[9]*x[7] + gn[11]*x[6];
        J[7] = gn[8]*y[4] - gn[10]*y[1] - gn[8]*y[0] - gn[9]*y[3] - gn[11]*y[2] + gn[10]*y[5] + gn[9]*y[7] + gn[11]*y[6];
        J[8] = gn[8]*z[4] - gn[10]*z[1] - gn[8]*z[0] - gn[9]*z[3] - gn[11]*z[2] + gn[10]*z[5] + gn[9]*z[7] + gn[11]*z[6];

        m_detJ[p] = J[0]*J[4]*J[8] - J[0]*J[5]*J[7] - J[1]*J[3]*J[8] + J[1]*J[5]*J[6] + J[2]*J[3]*J[7] - J[2]*J[4]*J[6];

        double invJ[9];
        invJ[0] = (J[4]*J[8]-J[5]*J[7])/m_detJ[p];
        invJ[1] = -(J[1]*J[8]-J[2]*J[7])/m_detJ[p];
        invJ[2] = (J[1]*J[5]-J[2]*J[4])/m_detJ[p];
        invJ[3] = -(J[3]*J[8]-J[5]*J[6])/m_detJ[p];
        invJ[4] = (J[0]*J[8]-J[2]*J[6])/m_detJ[p];
        invJ[5] = -(J[0]*J[5]-J[2]*J[3])/m_detJ[p];
        invJ[6] = (J[3]*J[7]-J[4]*J[6])/m_detJ[p];
        invJ[7] = -(J[0]*J[7]-J[1]*J[6])/m_detJ[p];
        invJ[8] = (J[0]*J[4]-J[1]*J[3])/m_detJ[p];

        // kernel_be[0..7]  = dN/dx,  [8..15] = dN/dy,  [16..23] = dN/dz
        m_kernel_be[p][0]  = - gn[0]*invJ[0] - gn[4]*invJ[1] - gn[8]*invJ[2];
        m_kernel_be[p][1]  =   gn[0]*invJ[0] - gn[5]*invJ[1] - gn[10]*invJ[2];
        m_kernel_be[p][2]  =   gn[1]*invJ[0] + gn[5]*invJ[1] - gn[11]*invJ[2];
        m_kernel_be[p][3]  =   gn[4]*invJ[1] - gn[1]*invJ[0] - gn[9]*invJ[2];
        m_kernel_be[p][4]  =   gn[8]*invJ[2] - gn[6]*invJ[1] - gn[2]*invJ[0];
        m_kernel_be[p][5]  =   gn[2]*invJ[0] - gn[7]*invJ[1] + gn[10]*invJ[2];
        m_kernel_be[p][6]  =   gn[3]*invJ[0] + gn[7]*invJ[1] + gn[11]*invJ[2];
        m_kernel_be[p][7]  =   gn[6]*invJ[1] - gn[3]*invJ[0] + gn[9]*invJ[2];
        m_kernel_be[p][8]  = - gn[0]*invJ[3] - gn[4]*invJ[4] - gn[8]*invJ[5];
        m_kernel_be[p][9]  =   gn[0]*invJ[3] - gn[5]*invJ[4] - gn[10]*invJ[5];
        m_kernel_be[p][10] =   gn[1]*invJ[3] + gn[5]*invJ[4] - gn[11]*invJ[5];
        m_kernel_be[p][11] =   gn[4]*invJ[4] - gn[1]*invJ[3] - gn[9]*invJ[5];
        m_kernel_be[p][12] =   gn[8]*invJ[5] - gn[6]*invJ[4] - gn[2]*invJ[3];
        m_kernel_be[p][13] =   gn[2]*invJ[3] - gn[7]*invJ[4] + gn[10]*invJ[5];
        m_kernel_be[p][14] =   gn[3]*invJ[3] + gn[7]*invJ[4] + gn[11]*invJ[5];
        m_kernel_be[p][15] =   gn[6]*invJ[4] - gn[3]*invJ[3] + gn[9]*invJ[5];
        m_kernel_be[p][16] = - gn[0]*invJ[6] - gn[4]*invJ[7] - gn[8]*invJ[8];
        m_kernel_be[p][17] =   gn[0]*invJ[6] - gn[5]*invJ[7] - gn[10]*invJ[8];
        m_kernel_be[p][18] =   gn[1]*invJ[6] + gn[5]*invJ[7] - gn[11]*invJ[8];
        m_kernel_be[p][19] =   gn[4]*invJ[7] - gn[1]*invJ[6] - gn[9]*invJ[8];
        m_kernel_be[p][20] =   gn[8]*invJ[8] - gn[6]*invJ[7] - gn[2]*invJ[6];
        m_kernel_be[p][21] =   gn[2]*invJ[6] - gn[7]*invJ[7] + gn[10]*invJ[8];
        m_kernel_be[p][22] =   gn[3]*invJ[6] + gn[7]*invJ[7] + gn[11]*invJ[8];
        m_kernel_be[p][23] =   gn[6]*invJ[7] - gn[3]*invJ[6] + gn[9]*invJ[8];
    }
}

void CH8::Write(COutputter &output)
{
	output << setw(11) << nodes_[0]->NodeNumber << setw(9) << nodes_[1]->NodeNumber 
		<< setw(9) << nodes_[2]->NodeNumber << setw(9) << nodes_[3]->NodeNumber 
		<< setw(9) << nodes_[4]->NodeNumber << setw(9) << nodes_[5]->NodeNumber 
		<< setw(9) << nodes_[6]->NodeNumber << setw(9) << nodes_[7]->NodeNumber 
		<< setw(12) << ElementMaterial_->nset << endl;
}

void CH8::GenerateLocationMatrix()
{
	unsigned int i = 0;
	for (unsigned int N = 0; N < NEN_; N++)
		for (unsigned int D = 0; D < 3; D++)
			LocationMatrix_[i++] = nodes_[N]->bcode[D];
}

void CH8::ElementStiffness(double *Matrix)
{
	clear(Matrix, SizeOfStiffnessMatrix());

	// Construct constitutive matrix
	CH8Material* material = static_cast<CH8Material*>(ElementMaterial_);	// Pointer to material of the element
	double v = material->nu;
	double k = material->E * (1 - v) / (1 + v) / (1 - 2 * v);
	double D[3];

	D[0] = k;
	D[1] = k * v / (1 - v);
	D[2] = k * (1 - 2 * v) / 2.0 / (1 - v);

	// 节点坐标
	double x[8], y[8], z[8];
	for (unsigned int i = 0; i < 8; i++)
	{
		x[i] = nodes_[i]->XYZ[0];
		y[i] = nodes_[i]->XYZ[1];
		z[i] = nodes_[i]->XYZ[2];
	}
	
	// 等参单元积分点位置
	const double xi8[8]   = { 0.577350269189626 , 0.577350269189626 ,-0.577350269189626 ,-0.577350269189626 , 0.577350269189626 ,0.577350269189626 ,-0.577350269189626 ,-0.577350269189626 };
	const double eta8[8]  = {-0.577350269189626 , 0.577350269189626 , 0.577350269189626 ,-0.577350269189626 ,-0.577350269189626 ,0.577350269189626 , 0.577350269189626 ,-0.577350269189626 };
	const double zeta8[8] = {-0.577350269189626 ,-0.577350269189626 ,-0.577350269189626 ,-0.577350269189626 , 0.577350269189626 ,0.577350269189626 , 0.577350269189626 , 0.577350269189626 };

	// 求解雅可比行列式及其逆矩阵
	for (unsigned p = 0; p < 8; p++)
	{
		double xi = xi8[p];
		double eta = eta8[p];
		double zeta = zeta8[p];

		double gn[12];
		gn[0] = (1-eta)*(1-zeta) * 0.125;
		gn[1] = (1+eta)*(1-zeta) * 0.125;
		gn[2] = (1-eta)*(1+zeta) * 0.125;
		gn[3] = (1+eta)*(1+zeta) * 0.125;
		gn[4] = (1-xi)*(1-zeta) * 0.125;
		gn[5] = (1+xi)*(1-zeta) * 0.125;
		gn[6] = (1-xi)*(1+zeta) * 0.125;
		gn[7] = (1+xi)*(1+zeta) * 0.125;
		gn[8] = (1-eta)*(1-xi) * 0.125;
		gn[9] = (1+eta)*(1-xi) * 0.125;
		gn[10] = (1-eta)*(1+xi) * 0.125;
		gn[11] = (1+eta)*(1+xi) * 0.125;

		double J[9];
		J[0] = gn[0]*x[1] - gn[0]*x[0] + gn[1]*x[2] - gn[1]*x[3] - gn[2]*x[4] + gn[2]*x[5] + gn[3]*x[6] - gn[3]*x[7];
		J[1] = gn[0]*y[1] - gn[0]*y[0] + gn[1]*y[2] - gn[1]*y[3] - gn[2]*y[4] + gn[2]*y[5] + gn[3]*y[6] - gn[3]*y[7];
		J[2] = gn[0]*z[1] - gn[0]*z[0] + gn[1]*z[2] - gn[1]*z[3] - gn[2]*z[4] + gn[2]*z[5] + gn[3]*z[6] - gn[3]*z[7];
		J[3] = gn[4]*x[3] - gn[5]*x[1] - gn[4]*x[0] + gn[5]*x[2] - gn[6]*x[4] - gn[7]*x[5] + gn[6]*x[7] + gn[7]*x[6];
		J[4] = gn[4]*y[3] - gn[5]*y[1] - gn[4]*y[0] + gn[5]*y[2] - gn[6]*y[4] - gn[7]*y[5] + gn[6]*y[7] + gn[7]*y[6];
		J[5] = gn[4]*z[3] - gn[5]*z[1] - gn[4]*z[0] + gn[5]*z[2] - gn[6]*z[4] - gn[7]*z[5] + gn[6]*z[7] + gn[7]*z[6];
		J[6] = gn[8]*x[4] - gn[10]*x[1] - gn[8]*x[0] - gn[9]*x[3] - gn[11]*x[2] + gn[10]*x[5] + gn[9]*x[7] + gn[11]*x[6];
		J[7] = gn[8]*y[4] - gn[10]*y[1] - gn[8]*y[0] - gn[9]*y[3] - gn[11]*y[2] + gn[10]*y[5] + gn[9]*y[7] + gn[11]*y[6];
		J[8] = gn[8]*z[4] - gn[10]*z[1] - gn[8]*z[0] - gn[9]*z[3] - gn[11]*z[2] + gn[10]*z[5] + gn[9]*z[7] + gn[11]*z[6];

		double detJ = J[0]*J[4]*J[8] - J[0]*J[5]*J[7] - J[1]*J[3]*J[8] + J[1]*J[5]*J[6] + J[2]*J[3]*J[7] - J[2]*J[4]*J[6];

		double invJ[9];
		invJ[0] = (J[4]*J[8]-J[5]*J[7])/detJ;
		invJ[1] = -(J[1]*J[8]-J[2]*J[7])/detJ;
		invJ[2] = (J[1]*J[5]-J[2]*J[4])/detJ;
		invJ[3] = -(J[3]*J[8]-J[5]*J[6])/detJ;
		invJ[4] = (J[0]*J[8]-J[2]*J[6])/detJ;
		invJ[5] = -(J[0]*J[5]-J[2]*J[3])/detJ;
		invJ[6] = (J[3]*J[7]-J[4]*J[6])/detJ;
		invJ[7] = -(J[0]*J[7]-J[1]*J[6])/detJ;
		invJ[8] = (J[0]*J[4]-J[1]*J[3])/detJ;

		double kernel_be[24];
		kernel_be[0] = - gn[0]*invJ[0] - gn[4]*invJ[1] - gn[8]*invJ[2];
		kernel_be[1] = gn[0]*invJ[0] - gn[5]*invJ[1] - gn[10]*invJ[2];
		kernel_be[2] = gn[1]*invJ[0] + gn[5]*invJ[1] - gn[11]*invJ[2];
		kernel_be[3] = gn[4]*invJ[1] - gn[1]*invJ[0] - gn[9]*invJ[2];
		kernel_be[4] = gn[8]*invJ[2] - gn[6]*invJ[1] - gn[2]*invJ[0];
		kernel_be[5] = gn[2]*invJ[0] - gn[7]*invJ[1] + gn[10]*invJ[2];
		kernel_be[6] = gn[3]*invJ[0] + gn[7]*invJ[1] + gn[11]*invJ[2];
		kernel_be[7] = gn[6]*invJ[1] - gn[3]*invJ[0] + gn[9]*invJ[2];
		kernel_be[8] = - gn[0]*invJ[3] - gn[4]*invJ[4] - gn[8]*invJ[5];
		kernel_be[9] = gn[0]*invJ[3] - gn[5]*invJ[4] - gn[10]*invJ[5];
		kernel_be[10] = gn[1]*invJ[3] + gn[5]*invJ[4] - gn[11]*invJ[5];
		kernel_be[11] = gn[4]*invJ[4] - gn[1]*invJ[3] - gn[9]*invJ[5];
		kernel_be[12] = gn[8]*invJ[5] - gn[6]*invJ[4] - gn[2]*invJ[3];
		kernel_be[13] = gn[2]*invJ[3] - gn[7]*invJ[4] + gn[10]*invJ[5];
		kernel_be[14] = gn[3]*invJ[3] + gn[7]*invJ[4] + gn[11]*invJ[5];
		kernel_be[15] = gn[6]*invJ[4] - gn[3]*invJ[3] + gn[9]*invJ[5];
		kernel_be[16] = - gn[0]*invJ[6] - gn[4]*invJ[7] - gn[8]*invJ[8];
		kernel_be[17] = gn[0]*invJ[6] - gn[5]*invJ[7] - gn[10]*invJ[8];
		kernel_be[18] = gn[1]*invJ[6] + gn[5]*invJ[7] - gn[11]*invJ[8];
		kernel_be[19] = gn[4]*invJ[7] - gn[1]*invJ[6] - gn[9]*invJ[8];
		kernel_be[20] = gn[8]*invJ[8] - gn[6]*invJ[7] - gn[2]*invJ[6];
		kernel_be[21] = gn[2]*invJ[6] - gn[7]*invJ[7] + gn[10]*invJ[8];
		kernel_be[22] = gn[3]*invJ[6] + gn[7]*invJ[7] + gn[11]*invJ[8];
		kernel_be[23] = gn[6]*invJ[7] - gn[3]*invJ[6] + gn[9]*invJ[8];

		// --- 模块 D: 组装应变-位移矩阵 B (6 x 24) ---
        double B[6][24] = {0.0};
        for (int i = 0; i < 8; i++) 
        {
            // 获取当前节点 i 的 3 个自由度 (u, v, w) 在 B 矩阵中对应的列索引
            int col_u = i * 3;
            int col_v = i * 3 + 1;
            int col_w = i * 3 + 2;

            // 🌟 【终极修正】：采用 H8.cpp 独有的按方向分块的存储方言！
            double dN_dx = kernel_be[i];         // 前8个是对 x 的导数
            double dN_dy = kernel_be[i + 8];     // 中间8个是对 y 的导数
            double dN_dz = kernel_be[i + 16];    // 最后8个是对 z 的导数

            // 1. 填充正应变 (主对角阶梯)
            B[0][col_u] = dN_dx; // eps_xx = du/dx
            B[1][col_v] = dN_dy; // eps_yy = dv/dy
            B[2][col_w] = dN_dz; // eps_zz = dw/dz

            // 2. 填充工程剪切应变 (交叉导数，注意 Voigt 顺序 xy, yz, zx)
            B[3][col_u] = dN_dy; B[3][col_v] = dN_dx; // gamma_xy
            B[4][col_v] = dN_dz; B[4][col_w] = dN_dy; // gamma_yz
            B[5][col_u] = dN_dz; B[5][col_w] = dN_dx; // gamma_zx
        }

#ifdef _DEBUG_
		// --- 调试输出：检查 B 矩阵的正确性 ---
		if (p == 0) // 只输出第一个积分点的 B 矩阵，避免过多信息
		{
			COutputter* Output = COutputter::GetInstance();
        	*Output << "\n=== Strain-Displacement Matrix (B Matrix) at Gauss Point 1 ===" << endl;
			std::cout << "B matrix at Gauss point " << p << ":\n";
			for (int m = 0; m < 6; m++) {
				for (int n = 0; n < 24; n++) {
					std::cout << B[m][n] << " ";
				}
				std::cout << "\n";
			}
			*Output << "==============================================================\n" << endl;
		}
#endif

		// construct element stiffness matrix
		Matrix[0] += detJ * (D[0]*kernel_be[0]*kernel_be[0] + D[2]*kernel_be[8]*kernel_be[8] + D[2]*kernel_be[16]*kernel_be[16]);
		Matrix[1] += detJ * (D[2]*kernel_be[0]*kernel_be[0] + D[0]*kernel_be[8]*kernel_be[8] + D[2]*kernel_be[16]*kernel_be[16]);
		Matrix[2] += detJ * (D[1]*kernel_be[0]*kernel_be[8] + D[2]*kernel_be[0]*kernel_be[8]);
		Matrix[3] += detJ * (D[2]*kernel_be[0]*kernel_be[0] + D[2]*kernel_be[8]*kernel_be[8] + D[0]*kernel_be[16]*kernel_be[16]);
		Matrix[4] += detJ * (D[1]*kernel_be[8]*kernel_be[16] + D[2]*kernel_be[8]*kernel_be[16]);
		Matrix[5] += detJ * (D[1]*kernel_be[0]*kernel_be[16] + D[2]*kernel_be[0]*kernel_be[16]);
		Matrix[6] += detJ * (D[0]*kernel_be[1]*kernel_be[1] + D[2]*kernel_be[9]*kernel_be[9] + D[2]*kernel_be[17]*kernel_be[17]);
		Matrix[7] += detJ * (D[1]*kernel_be[1]*kernel_be[16] + D[2]*kernel_be[0]*kernel_be[17]);
		Matrix[8] += detJ * (D[1]*kernel_be[1]*kernel_be[8] + D[2]*kernel_be[0]*kernel_be[9]);
		Matrix[9] += detJ * (D[0]*kernel_be[0]*kernel_be[1] + D[2]*kernel_be[8]*kernel_be[9] + D[2]*kernel_be[16]*kernel_be[17]);
		Matrix[10] += detJ * (D[2]*kernel_be[1]*kernel_be[1] + D[0]*kernel_be[9]*kernel_be[9] + D[2]*kernel_be[17]*kernel_be[17]);
		Matrix[11] += detJ * (D[1]*kernel_be[1]*kernel_be[9] + D[2]*kernel_be[1]*kernel_be[9]);
		Matrix[12] += detJ * (D[1]*kernel_be[9]*kernel_be[16] + D[2]*kernel_be[8]*kernel_be[17]);
		Matrix[13] += detJ * (D[2]*kernel_be[0]*kernel_be[1] + D[0]*kernel_be[8]*kernel_be[9] + D[2]*kernel_be[16]*kernel_be[17]);
		Matrix[14] += detJ * (D[1]*kernel_be[0]*kernel_be[9] + D[2]*kernel_be[1]*kernel_be[8]);
		Matrix[15] += detJ * (D[2]*kernel_be[1]*kernel_be[1] + D[2]*kernel_be[9]*kernel_be[9] + D[0]*kernel_be[17]*kernel_be[17]);
		Matrix[16] += detJ * (D[1]*kernel_be[9]*kernel_be[17] + D[2]*kernel_be[9]*kernel_be[17]);
		Matrix[17] += detJ * (D[1]*kernel_be[1]*kernel_be[17] + D[2]*kernel_be[1]*kernel_be[17]);
		Matrix[18] += detJ * (D[2]*kernel_be[0]*kernel_be[1] + D[2]*kernel_be[8]*kernel_be[9] + D[0]*kernel_be[16]*kernel_be[17]);
		Matrix[19] += detJ * (D[1]*kernel_be[8]*kernel_be[17] + D[2]*kernel_be[9]*kernel_be[16]);
		Matrix[20] += detJ * (D[1]*kernel_be[0]*kernel_be[17] + D[2]*kernel_be[1]*kernel_be[16]);
		Matrix[21] += detJ * (D[0]*kernel_be[2]*kernel_be[2] + D[2]*kernel_be[10]*kernel_be[10] + D[2]*kernel_be[18]*kernel_be[18]);
		Matrix[22] += detJ * (D[1]*kernel_be[2]*kernel_be[17] + D[2]*kernel_be[1]*kernel_be[18]);
		Matrix[23] += detJ * (D[1]*kernel_be[2]*kernel_be[9] + D[2]*kernel_be[1]*kernel_be[10]);
		Matrix[24] += detJ * (D[0]*kernel_be[1]*kernel_be[2] + D[2]*kernel_be[9]*kernel_be[10] + D[2]*kernel_be[17]*kernel_be[18]);
		Matrix[25] += detJ * (D[1]*kernel_be[2]*kernel_be[16] + D[2]*kernel_be[0]*kernel_be[18]);
		Matrix[26] += detJ * (D[1]*kernel_be[2]*kernel_be[8] + D[2]*kernel_be[0]*kernel_be[10]);
		Matrix[27] += detJ * (D[0]*kernel_be[0]*kernel_be[2] + D[2]*kernel_be[8]*kernel_be[10] + D[2]*kernel_be[16]*kernel_be[18]);
		Matrix[28] += detJ * (D[2]*kernel_be[2]*kernel_be[2] + D[0]*kernel_be[10]*kernel_be[10] + D[2]*kernel_be[18]*kernel_be[18]);
		Matrix[29] += detJ * (D[1]*kernel_be[2]*kernel_be[10] + D[2]*kernel_be[2]*kernel_be[10]);
		Matrix[30] += detJ * (D[1]*kernel_be[10]*kernel_be[17] + D[2]*kernel_be[9]*kernel_be[18]);
		Matrix[31] += detJ * (D[2]*kernel_be[1]*kernel_be[2] + D[0]*kernel_be[9]*kernel_be[10] + D[2]*kernel_be[17]*kernel_be[18]);
		Matrix[32] += detJ * (D[1]*kernel_be[1]*kernel_be[10] + D[2]*kernel_be[2]*kernel_be[9]);
		Matrix[33] += detJ * (D[1]*kernel_be[10]*kernel_be[16] + D[2]*kernel_be[8]*kernel_be[18]);
		Matrix[34] += detJ * (D[2]*kernel_be[0]*kernel_be[2] + D[0]*kernel_be[8]*kernel_be[10] + D[2]*kernel_be[16]*kernel_be[18]);
		Matrix[35] += detJ * (D[1]*kernel_be[0]*kernel_be[10] + D[2]*kernel_be[2]*kernel_be[8]);
		Matrix[36] += detJ * (D[2]*kernel_be[2]*kernel_be[2] + D[2]*kernel_be[10]*kernel_be[10] + D[0]*kernel_be[18]*kernel_be[18]);
		Matrix[37] += detJ * (D[1]*kernel_be[10]*kernel_be[18] + D[2]*kernel_be[10]*kernel_be[18]);
		Matrix[38] += detJ * (D[1]*kernel_be[2]*kernel_be[18] + D[2]*kernel_be[2]*kernel_be[18]);
		Matrix[39] += detJ * (D[2]*kernel_be[1]*kernel_be[2] + D[2]*kernel_be[9]*kernel_be[10] + D[0]*kernel_be[17]*kernel_be[18]);
		Matrix[40] += detJ * (D[1]*kernel_be[9]*kernel_be[18] + D[2]*kernel_be[10]*kernel_be[17]);
		Matrix[41] += detJ * (D[1]*kernel_be[1]*kernel_be[18] + D[2]*kernel_be[2]*kernel_be[17]);
		Matrix[42] += detJ * (D[2]*kernel_be[0]*kernel_be[2] + D[2]*kernel_be[8]*kernel_be[10] + D[0]*kernel_be[16]*kernel_be[18]);
		Matrix[43] += detJ * (D[1]*kernel_be[8]*kernel_be[18] + D[2]*kernel_be[10]*kernel_be[16]);
		Matrix[44] += detJ * (D[1]*kernel_be[0]*kernel_be[18] + D[2]*kernel_be[2]*kernel_be[16]);
		Matrix[45] += detJ * (D[0]*kernel_be[3]*kernel_be[3] + D[2]*kernel_be[11]*kernel_be[11] + D[2]*kernel_be[19]*kernel_be[19]);
		Matrix[46] += detJ * (D[1]*kernel_be[3]*kernel_be[18] + D[2]*kernel_be[2]*kernel_be[19]);
		Matrix[47] += detJ * (D[1]*kernel_be[3]*kernel_be[10] + D[2]*kernel_be[2]*kernel_be[11]);
		Matrix[48] += detJ * (D[0]*kernel_be[2]*kernel_be[3] + D[2]*kernel_be[10]*kernel_be[11] + D[2]*kernel_be[18]*kernel_be[19]);
		Matrix[49] += detJ * (D[1]*kernel_be[3]*kernel_be[17] + D[2]*kernel_be[1]*kernel_be[19]);
		Matrix[50] += detJ * (D[1]*kernel_be[3]*kernel_be[9] + D[2]*kernel_be[1]*kernel_be[11]);
		Matrix[51] += detJ * (D[0]*kernel_be[1]*kernel_be[3] + D[2]*kernel_be[9]*kernel_be[11] + D[2]*kernel_be[17]*kernel_be[19]);
		Matrix[52] += detJ * (D[1]*kernel_be[3]*kernel_be[16] + D[2]*kernel_be[0]*kernel_be[19]);
		Matrix[53] += detJ * (D[1]*kernel_be[3]*kernel_be[8] + D[2]*kernel_be[0]*kernel_be[11]);
		Matrix[54] += detJ * (D[0]*kernel_be[0]*kernel_be[3] + D[2]*kernel_be[8]*kernel_be[11] + D[2]*kernel_be[16]*kernel_be[19]);
		Matrix[55] += detJ * (D[2]*kernel_be[3]*kernel_be[3] + D[0]*kernel_be[11]*kernel_be[11] + D[2]*kernel_be[19]*kernel_be[19]);
		Matrix[56] += detJ * (D[1]*kernel_be[3]*kernel_be[11] + D[2]*kernel_be[3]*kernel_be[11]);
		Matrix[57] += detJ * (D[1]*kernel_be[11]*kernel_be[18] + D[2]*kernel_be[10]*kernel_be[19]);
		Matrix[58] += detJ * (D[2]*kernel_be[2]*kernel_be[3] + D[0]*kernel_be[10]*kernel_be[11] + D[2]*kernel_be[18]*kernel_be[19]);
		Matrix[59] += detJ * (D[1]*kernel_be[2]*kernel_be[11] + D[2]*kernel_be[3]*kernel_be[10]);
		Matrix[60] += detJ * (D[1]*kernel_be[11]*kernel_be[17] + D[2]*kernel_be[9]*kernel_be[19]);
		Matrix[61] += detJ * (D[2]*kernel_be[1]*kernel_be[3] + D[0]*kernel_be[9]*kernel_be[11] + D[2]*kernel_be[17]*kernel_be[19]);
		Matrix[62] += detJ * (D[1]*kernel_be[1]*kernel_be[11] + D[2]*kernel_be[3]*kernel_be[9]);
		Matrix[63] += detJ * (D[1]*kernel_be[11]*kernel_be[16] + D[2]*kernel_be[8]*kernel_be[19]);
		Matrix[64] += detJ * (D[2]*kernel_be[0]*kernel_be[3] + D[0]*kernel_be[8]*kernel_be[11] + D[2]*kernel_be[16]*kernel_be[19]);
		Matrix[65] += detJ * (D[1]*kernel_be[0]*kernel_be[11] + D[2]*kernel_be[3]*kernel_be[8]);
		Matrix[66] += detJ * (D[2]*kernel_be[3]*kernel_be[3] + D[2]*kernel_be[11]*kernel_be[11] + D[0]*kernel_be[19]*kernel_be[19]);
		Matrix[67] += detJ * (D[1]*kernel_be[11]*kernel_be[19] + D[2]*kernel_be[11]*kernel_be[19]);
		Matrix[68] += detJ * (D[1]*kernel_be[3]*kernel_be[19] + D[2]*kernel_be[3]*kernel_be[19]);
		Matrix[69] += detJ * (D[2]*kernel_be[2]*kernel_be[3] + D[2]*kernel_be[10]*kernel_be[11] + D[0]*kernel_be[18]*kernel_be[19]);
		Matrix[70] += detJ * (D[1]*kernel_be[10]*kernel_be[19] + D[2]*kernel_be[11]*kernel_be[18]);
		Matrix[71] += detJ * (D[1]*kernel_be[2]*kernel_be[19] + D[2]*kernel_be[3]*kernel_be[18]);
		Matrix[72] += detJ * (D[2]*kernel_be[1]*kernel_be[3] + D[2]*kernel_be[9]*kernel_be[11] + D[0]*kernel_be[17]*kernel_be[19]);
		Matrix[73] += detJ * (D[1]*kernel_be[9]*kernel_be[19] + D[2]*kernel_be[11]*kernel_be[17]);
		Matrix[74] += detJ * (D[1]*kernel_be[1]*kernel_be[19] + D[2]*kernel_be[3]*kernel_be[17]);
		Matrix[75] += detJ * (D[2]*kernel_be[0]*kernel_be[3] + D[2]*kernel_be[8]*kernel_be[11] + D[0]*kernel_be[16]*kernel_be[19]);
		Matrix[76] += detJ * (D[1]*kernel_be[8]*kernel_be[19] + D[2]*kernel_be[11]*kernel_be[16]);
		Matrix[77] += detJ * (D[1]*kernel_be[0]*kernel_be[19] + D[2]*kernel_be[3]*kernel_be[16]);
		Matrix[78] += detJ * (D[0]*kernel_be[4]*kernel_be[4] + D[2]*kernel_be[12]*kernel_be[12] + D[2]*kernel_be[20]*kernel_be[20]);
		Matrix[79] += detJ * (D[1]*kernel_be[4]*kernel_be[19] + D[2]*kernel_be[3]*kernel_be[20]);
		Matrix[80] += detJ * (D[1]*kernel_be[4]*kernel_be[11] + D[2]*kernel_be[3]*kernel_be[12]);
		Matrix[81] += detJ * (D[0]*kernel_be[3]*kernel_be[4] + D[2]*kernel_be[11]*kernel_be[12] + D[2]*kernel_be[19]*kernel_be[20]);
		Matrix[82] += detJ * (D[1]*kernel_be[4]*kernel_be[18] + D[2]*kernel_be[2]*kernel_be[20]);
		Matrix[83] += detJ * (D[1]*kernel_be[4]*kernel_be[10] + D[2]*kernel_be[2]*kernel_be[12]);
		Matrix[84] += detJ * (D[0]*kernel_be[2]*kernel_be[4] + D[2]*kernel_be[10]*kernel_be[12] + D[2]*kernel_be[18]*kernel_be[20]);
		Matrix[85] += detJ * (D[1]*kernel_be[4]*kernel_be[17] + D[2]*kernel_be[1]*kernel_be[20]);
		Matrix[86] += detJ * (D[1]*kernel_be[4]*kernel_be[9] + D[2]*kernel_be[1]*kernel_be[12]);
		Matrix[87] += detJ * (D[0]*kernel_be[1]*kernel_be[4] + D[2]*kernel_be[9]*kernel_be[12] + D[2]*kernel_be[17]*kernel_be[20]);
		Matrix[88] += detJ * (D[1]*kernel_be[4]*kernel_be[16] + D[2]*kernel_be[0]*kernel_be[20]);
		Matrix[89] += detJ * (D[1]*kernel_be[4]*kernel_be[8] + D[2]*kernel_be[0]*kernel_be[12]);
		Matrix[90] += detJ * (D[0]*kernel_be[0]*kernel_be[4] + D[2]*kernel_be[8]*kernel_be[12] + D[2]*kernel_be[16]*kernel_be[20]);
		Matrix[91] += detJ * (D[2]*kernel_be[4]*kernel_be[4] + D[0]*kernel_be[12]*kernel_be[12] + D[2]*kernel_be[20]*kernel_be[20]);
		Matrix[92] += detJ * (D[1]*kernel_be[4]*kernel_be[12] + D[2]*kernel_be[4]*kernel_be[12]);
		Matrix[93] += detJ * (D[1]*kernel_be[12]*kernel_be[19] + D[2]*kernel_be[11]*kernel_be[20]);
		Matrix[94] += detJ * (D[2]*kernel_be[3]*kernel_be[4] + D[0]*kernel_be[11]*kernel_be[12] + D[2]*kernel_be[19]*kernel_be[20]);
		Matrix[95] += detJ * (D[1]*kernel_be[3]*kernel_be[12] + D[2]*kernel_be[4]*kernel_be[11]);
		Matrix[96] += detJ * (D[1]*kernel_be[12]*kernel_be[18] + D[2]*kernel_be[10]*kernel_be[20]);
		Matrix[97] += detJ * (D[2]*kernel_be[2]*kernel_be[4] + D[0]*kernel_be[10]*kernel_be[12] + D[2]*kernel_be[18]*kernel_be[20]);
		Matrix[98] += detJ * (D[1]*kernel_be[2]*kernel_be[12] + D[2]*kernel_be[4]*kernel_be[10]);
		Matrix[99] += detJ * (D[1]*kernel_be[12]*kernel_be[17] + D[2]*kernel_be[9]*kernel_be[20]);
		Matrix[100] += detJ * (D[2]*kernel_be[1]*kernel_be[4] + D[0]*kernel_be[9]*kernel_be[12] + D[2]*kernel_be[17]*kernel_be[20]);
		Matrix[101] += detJ * (D[1]*kernel_be[1]*kernel_be[12] + D[2]*kernel_be[4]*kernel_be[9]);
		Matrix[102] += detJ * (D[1]*kernel_be[12]*kernel_be[16] + D[2]*kernel_be[8]*kernel_be[20]);
		Matrix[103] += detJ * (D[2]*kernel_be[0]*kernel_be[4] + D[0]*kernel_be[8]*kernel_be[12] + D[2]*kernel_be[16]*kernel_be[20]);
		Matrix[104] += detJ * (D[1]*kernel_be[0]*kernel_be[12] + D[2]*kernel_be[4]*kernel_be[8]);
		Matrix[105] += detJ * (D[2]*kernel_be[4]*kernel_be[4] + D[2]*kernel_be[12]*kernel_be[12] + D[0]*kernel_be[20]*kernel_be[20]);
		Matrix[106] += detJ * (D[1]*kernel_be[12]*kernel_be[20] + D[2]*kernel_be[12]*kernel_be[20]);
		Matrix[107] += detJ * (D[1]*kernel_be[4]*kernel_be[20] + D[2]*kernel_be[4]*kernel_be[20]);
		Matrix[108] += detJ * (D[2]*kernel_be[3]*kernel_be[4] + D[2]*kernel_be[11]*kernel_be[12] + D[0]*kernel_be[19]*kernel_be[20]);
		Matrix[109] += detJ * (D[1]*kernel_be[11]*kernel_be[20] + D[2]*kernel_be[12]*kernel_be[19]);
		Matrix[110] += detJ * (D[1]*kernel_be[3]*kernel_be[20] + D[2]*kernel_be[4]*kernel_be[19]);
		Matrix[111] += detJ * (D[2]*kernel_be[2]*kernel_be[4] + D[2]*kernel_be[10]*kernel_be[12] + D[0]*kernel_be[18]*kernel_be[20]);
		Matrix[112] += detJ * (D[1]*kernel_be[10]*kernel_be[20] + D[2]*kernel_be[12]*kernel_be[18]);
		Matrix[113] += detJ * (D[1]*kernel_be[2]*kernel_be[20] + D[2]*kernel_be[4]*kernel_be[18]);
		Matrix[114] += detJ * (D[2]*kernel_be[1]*kernel_be[4] + D[2]*kernel_be[9]*kernel_be[12] + D[0]*kernel_be[17]*kernel_be[20]);
		Matrix[115] += detJ * (D[1]*kernel_be[9]*kernel_be[20] + D[2]*kernel_be[12]*kernel_be[17]);
		Matrix[116] += detJ * (D[1]*kernel_be[1]*kernel_be[20] + D[2]*kernel_be[4]*kernel_be[17]);
		Matrix[117] += detJ * (D[2]*kernel_be[0]*kernel_be[4] + D[2]*kernel_be[8]*kernel_be[12] + D[0]*kernel_be[16]*kernel_be[20]);
		Matrix[118] += detJ * (D[1]*kernel_be[8]*kernel_be[20] + D[2]*kernel_be[12]*kernel_be[16]);
		Matrix[119] += detJ * (D[1]*kernel_be[0]*kernel_be[20] + D[2]*kernel_be[4]*kernel_be[16]);
		Matrix[120] += detJ * (D[0]*kernel_be[5]*kernel_be[5] + D[2]*kernel_be[13]*kernel_be[13] + D[2]*kernel_be[21]*kernel_be[21]);
		Matrix[121] += detJ * (D[1]*kernel_be[5]*kernel_be[20] + D[2]*kernel_be[4]*kernel_be[21]);
		Matrix[122] += detJ * (D[1]*kernel_be[5]*kernel_be[12] + D[2]*kernel_be[4]*kernel_be[13]);
		Matrix[123] += detJ * (D[0]*kernel_be[4]*kernel_be[5] + D[2]*kernel_be[12]*kernel_be[13] + D[2]*kernel_be[20]*kernel_be[21]);
		Matrix[124] += detJ * (D[1]*kernel_be[5]*kernel_be[19] + D[2]*kernel_be[3]*kernel_be[21]);
		Matrix[125] += detJ * (D[1]*kernel_be[5]*kernel_be[11] + D[2]*kernel_be[3]*kernel_be[13]);
		Matrix[126] += detJ * (D[0]*kernel_be[3]*kernel_be[5] + D[2]*kernel_be[11]*kernel_be[13] + D[2]*kernel_be[19]*kernel_be[21]);
		Matrix[127] += detJ * (D[1]*kernel_be[5]*kernel_be[18] + D[2]*kernel_be[2]*kernel_be[21]);
		Matrix[128] += detJ * (D[1]*kernel_be[5]*kernel_be[10] + D[2]*kernel_be[2]*kernel_be[13]);
		Matrix[129] += detJ * (D[0]*kernel_be[2]*kernel_be[5] + D[2]*kernel_be[10]*kernel_be[13] + D[2]*kernel_be[18]*kernel_be[21]);
		Matrix[130] += detJ * (D[1]*kernel_be[5]*kernel_be[17] + D[2]*kernel_be[1]*kernel_be[21]);
		Matrix[131] += detJ * (D[1]*kernel_be[5]*kernel_be[9] + D[2]*kernel_be[1]*kernel_be[13]);
		Matrix[132] += detJ * (D[0]*kernel_be[1]*kernel_be[5] + D[2]*kernel_be[9]*kernel_be[13] + D[2]*kernel_be[17]*kernel_be[21]);
		Matrix[133] += detJ * (D[1]*kernel_be[5]*kernel_be[16] + D[2]*kernel_be[0]*kernel_be[21]);
		Matrix[134] += detJ * (D[1]*kernel_be[5]*kernel_be[8] + D[2]*kernel_be[0]*kernel_be[13]);
		Matrix[135] += detJ * (D[0]*kernel_be[0]*kernel_be[5] + D[2]*kernel_be[8]*kernel_be[13] + D[2]*kernel_be[16]*kernel_be[21]);
		Matrix[136] += detJ * (D[2]*kernel_be[5]*kernel_be[5] + D[0]*kernel_be[13]*kernel_be[13] + D[2]*kernel_be[21]*kernel_be[21]);
		Matrix[137] += detJ * (D[1]*kernel_be[5]*kernel_be[13] + D[2]*kernel_be[5]*kernel_be[13]);
		Matrix[138] += detJ * (D[1]*kernel_be[13]*kernel_be[20] + D[2]*kernel_be[12]*kernel_be[21]);
		Matrix[139] += detJ * (D[2]*kernel_be[4]*kernel_be[5] + D[0]*kernel_be[12]*kernel_be[13] + D[2]*kernel_be[20]*kernel_be[21]);
		Matrix[140] += detJ * (D[1]*kernel_be[4]*kernel_be[13] + D[2]*kernel_be[5]*kernel_be[12]);
		Matrix[141] += detJ * (D[1]*kernel_be[13]*kernel_be[19] + D[2]*kernel_be[11]*kernel_be[21]);
		Matrix[142] += detJ * (D[2]*kernel_be[3]*kernel_be[5] + D[0]*kernel_be[11]*kernel_be[13] + D[2]*kernel_be[19]*kernel_be[21]);
		Matrix[143] += detJ * (D[1]*kernel_be[3]*kernel_be[13] + D[2]*kernel_be[5]*kernel_be[11]);
		Matrix[144] += detJ * (D[1]*kernel_be[13]*kernel_be[18] + D[2]*kernel_be[10]*kernel_be[21]);
		Matrix[145] += detJ * (D[2]*kernel_be[2]*kernel_be[5] + D[0]*kernel_be[10]*kernel_be[13] + D[2]*kernel_be[18]*kernel_be[21]);
		Matrix[146] += detJ * (D[1]*kernel_be[2]*kernel_be[13] + D[2]*kernel_be[5]*kernel_be[10]);
		Matrix[147] += detJ * (D[1]*kernel_be[13]*kernel_be[17] + D[2]*kernel_be[9]*kernel_be[21]);
		Matrix[148] += detJ * (D[2]*kernel_be[1]*kernel_be[5] + D[0]*kernel_be[9]*kernel_be[13] + D[2]*kernel_be[17]*kernel_be[21]);
		Matrix[149] += detJ * (D[1]*kernel_be[1]*kernel_be[13] + D[2]*kernel_be[5]*kernel_be[9]);
		Matrix[150] += detJ * (D[1]*kernel_be[13]*kernel_be[16] + D[2]*kernel_be[8]*kernel_be[21]);
		Matrix[151] += detJ * (D[2]*kernel_be[0]*kernel_be[5] + D[0]*kernel_be[8]*kernel_be[13] + D[2]*kernel_be[16]*kernel_be[21]);
		Matrix[152] += detJ * (D[1]*kernel_be[0]*kernel_be[13] + D[2]*kernel_be[5]*kernel_be[8]);
		Matrix[153] += detJ * (D[2]*kernel_be[5]*kernel_be[5] + D[2]*kernel_be[13]*kernel_be[13] + D[0]*kernel_be[21]*kernel_be[21]);
		Matrix[154] += detJ * (D[1]*kernel_be[13]*kernel_be[21] + D[2]*kernel_be[13]*kernel_be[21]);
		Matrix[155] += detJ * (D[1]*kernel_be[5]*kernel_be[21] + D[2]*kernel_be[5]*kernel_be[21]);
		Matrix[156] += detJ * (D[2]*kernel_be[4]*kernel_be[5] + D[2]*kernel_be[12]*kernel_be[13] + D[0]*kernel_be[20]*kernel_be[21]);
		Matrix[157] += detJ * (D[1]*kernel_be[12]*kernel_be[21] + D[2]*kernel_be[13]*kernel_be[20]);
		Matrix[158] += detJ * (D[1]*kernel_be[4]*kernel_be[21] + D[2]*kernel_be[5]*kernel_be[20]);
		Matrix[159] += detJ * (D[2]*kernel_be[3]*kernel_be[5] + D[2]*kernel_be[11]*kernel_be[13] + D[0]*kernel_be[19]*kernel_be[21]);
		Matrix[160] += detJ * (D[1]*kernel_be[11]*kernel_be[21] + D[2]*kernel_be[13]*kernel_be[19]);
		Matrix[161] += detJ * (D[1]*kernel_be[3]*kernel_be[21] + D[2]*kernel_be[5]*kernel_be[19]);
		Matrix[162] += detJ * (D[2]*kernel_be[2]*kernel_be[5] + D[2]*kernel_be[10]*kernel_be[13] + D[0]*kernel_be[18]*kernel_be[21]);
		Matrix[163] += detJ * (D[1]*kernel_be[10]*kernel_be[21] + D[2]*kernel_be[13]*kernel_be[18]);
		Matrix[164] += detJ * (D[1]*kernel_be[2]*kernel_be[21] + D[2]*kernel_be[5]*kernel_be[18]);
		Matrix[165] += detJ * (D[2]*kernel_be[1]*kernel_be[5] + D[2]*kernel_be[9]*kernel_be[13] + D[0]*kernel_be[17]*kernel_be[21]);
		Matrix[166] += detJ * (D[1]*kernel_be[9]*kernel_be[21] + D[2]*kernel_be[13]*kernel_be[17]);
		Matrix[167] += detJ * (D[1]*kernel_be[1]*kernel_be[21] + D[2]*kernel_be[5]*kernel_be[17]);
		Matrix[168] += detJ * (D[2]*kernel_be[0]*kernel_be[5] + D[2]*kernel_be[8]*kernel_be[13] + D[0]*kernel_be[16]*kernel_be[21]);
		Matrix[169] += detJ * (D[1]*kernel_be[8]*kernel_be[21] + D[2]*kernel_be[13]*kernel_be[16]);
		Matrix[170] += detJ * (D[1]*kernel_be[0]*kernel_be[21] + D[2]*kernel_be[5]*kernel_be[16]);
		Matrix[171] += detJ * (D[0]*kernel_be[6]*kernel_be[6] + D[2]*kernel_be[14]*kernel_be[14] + D[2]*kernel_be[22]*kernel_be[22]);
		Matrix[172] += detJ * (D[1]*kernel_be[6]*kernel_be[21] + D[2]*kernel_be[5]*kernel_be[22]);
		Matrix[173] += detJ * (D[1]*kernel_be[6]*kernel_be[13] + D[2]*kernel_be[5]*kernel_be[14]);
		Matrix[174] += detJ * (D[0]*kernel_be[5]*kernel_be[6] + D[2]*kernel_be[13]*kernel_be[14] + D[2]*kernel_be[21]*kernel_be[22]);
		Matrix[175] += detJ * (D[1]*kernel_be[6]*kernel_be[20] + D[2]*kernel_be[4]*kernel_be[22]);
		Matrix[176] += detJ * (D[1]*kernel_be[6]*kernel_be[12] + D[2]*kernel_be[4]*kernel_be[14]);
		Matrix[177] += detJ * (D[0]*kernel_be[4]*kernel_be[6] + D[2]*kernel_be[12]*kernel_be[14] + D[2]*kernel_be[20]*kernel_be[22]);
		Matrix[178] += detJ * (D[1]*kernel_be[6]*kernel_be[19] + D[2]*kernel_be[3]*kernel_be[22]);
		Matrix[179] += detJ * (D[1]*kernel_be[6]*kernel_be[11] + D[2]*kernel_be[3]*kernel_be[14]);
		Matrix[180] += detJ * (D[0]*kernel_be[3]*kernel_be[6] + D[2]*kernel_be[11]*kernel_be[14] + D[2]*kernel_be[19]*kernel_be[22]);
		Matrix[181] += detJ * (D[1]*kernel_be[6]*kernel_be[18] + D[2]*kernel_be[2]*kernel_be[22]);
		Matrix[182] += detJ * (D[1]*kernel_be[6]*kernel_be[10] + D[2]*kernel_be[2]*kernel_be[14]);
		Matrix[183] += detJ * (D[0]*kernel_be[2]*kernel_be[6] + D[2]*kernel_be[10]*kernel_be[14] + D[2]*kernel_be[18]*kernel_be[22]);
		Matrix[184] += detJ * (D[1]*kernel_be[6]*kernel_be[17] + D[2]*kernel_be[1]*kernel_be[22]);
		Matrix[185] += detJ * (D[1]*kernel_be[6]*kernel_be[9] + D[2]*kernel_be[1]*kernel_be[14]);
		Matrix[186] += detJ * (D[0]*kernel_be[1]*kernel_be[6] + D[2]*kernel_be[9]*kernel_be[14] + D[2]*kernel_be[17]*kernel_be[22]);
		Matrix[187] += detJ * (D[1]*kernel_be[6]*kernel_be[16] + D[2]*kernel_be[0]*kernel_be[22]);
		Matrix[188] += detJ * (D[1]*kernel_be[6]*kernel_be[8] + D[2]*kernel_be[0]*kernel_be[14]);
		Matrix[189] += detJ * (D[0]*kernel_be[0]*kernel_be[6] + D[2]*kernel_be[8]*kernel_be[14] + D[2]*kernel_be[16]*kernel_be[22]);
		Matrix[190] += detJ * (D[2]*kernel_be[6]*kernel_be[6] + D[0]*kernel_be[14]*kernel_be[14] + D[2]*kernel_be[22]*kernel_be[22]);
		Matrix[191] += detJ * (D[1]*kernel_be[6]*kernel_be[14] + D[2]*kernel_be[6]*kernel_be[14]);
		Matrix[192] += detJ * (D[1]*kernel_be[14]*kernel_be[21] + D[2]*kernel_be[13]*kernel_be[22]);
		Matrix[193] += detJ * (D[2]*kernel_be[5]*kernel_be[6] + D[0]*kernel_be[13]*kernel_be[14] + D[2]*kernel_be[21]*kernel_be[22]);
		Matrix[194] += detJ * (D[1]*kernel_be[5]*kernel_be[14] + D[2]*kernel_be[6]*kernel_be[13]);
		Matrix[195] += detJ * (D[1]*kernel_be[14]*kernel_be[20] + D[2]*kernel_be[12]*kernel_be[22]);
		Matrix[196] += detJ * (D[2]*kernel_be[4]*kernel_be[6] + D[0]*kernel_be[12]*kernel_be[14] + D[2]*kernel_be[20]*kernel_be[22]);
		Matrix[197] += detJ * (D[1]*kernel_be[4]*kernel_be[14] + D[2]*kernel_be[6]*kernel_be[12]);
		Matrix[198] += detJ * (D[1]*kernel_be[14]*kernel_be[19] + D[2]*kernel_be[11]*kernel_be[22]);
		Matrix[199] += detJ * (D[2]*kernel_be[3]*kernel_be[6] + D[0]*kernel_be[11]*kernel_be[14] + D[2]*kernel_be[19]*kernel_be[22]);
		Matrix[200] += detJ * (D[1]*kernel_be[3]*kernel_be[14] + D[2]*kernel_be[6]*kernel_be[11]);
		Matrix[201] += detJ * (D[1]*kernel_be[14]*kernel_be[18] + D[2]*kernel_be[10]*kernel_be[22]);
		Matrix[202] += detJ * (D[2]*kernel_be[2]*kernel_be[6] + D[0]*kernel_be[10]*kernel_be[14] + D[2]*kernel_be[18]*kernel_be[22]);
		Matrix[203] += detJ * (D[1]*kernel_be[2]*kernel_be[14] + D[2]*kernel_be[6]*kernel_be[10]);
		Matrix[204] += detJ * (D[1]*kernel_be[14]*kernel_be[17] + D[2]*kernel_be[9]*kernel_be[22]);
		Matrix[205] += detJ * (D[2]*kernel_be[1]*kernel_be[6] + D[0]*kernel_be[9]*kernel_be[14] + D[2]*kernel_be[17]*kernel_be[22]);
		Matrix[206] += detJ * (D[1]*kernel_be[1]*kernel_be[14] + D[2]*kernel_be[6]*kernel_be[9]);
		Matrix[207] += detJ * (D[1]*kernel_be[14]*kernel_be[16] + D[2]*kernel_be[8]*kernel_be[22]);
		Matrix[208] += detJ * (D[2]*kernel_be[0]*kernel_be[6] + D[0]*kernel_be[8]*kernel_be[14] + D[2]*kernel_be[16]*kernel_be[22]);
		Matrix[209] += detJ * (D[1]*kernel_be[0]*kernel_be[14] + D[2]*kernel_be[6]*kernel_be[8]);
		Matrix[210] += detJ * (D[2]*kernel_be[6]*kernel_be[6] + D[2]*kernel_be[14]*kernel_be[14] + D[0]*kernel_be[22]*kernel_be[22]);
		Matrix[211] += detJ * (D[1]*kernel_be[14]*kernel_be[22] + D[2]*kernel_be[14]*kernel_be[22]);
		Matrix[212] += detJ * (D[1]*kernel_be[6]*kernel_be[22] + D[2]*kernel_be[6]*kernel_be[22]);
		Matrix[213] += detJ * (D[2]*kernel_be[5]*kernel_be[6] + D[2]*kernel_be[13]*kernel_be[14] + D[0]*kernel_be[21]*kernel_be[22]);
		Matrix[214] += detJ * (D[1]*kernel_be[13]*kernel_be[22] + D[2]*kernel_be[14]*kernel_be[21]);
		Matrix[215] += detJ * (D[1]*kernel_be[5]*kernel_be[22] + D[2]*kernel_be[6]*kernel_be[21]);
		Matrix[216] += detJ * (D[2]*kernel_be[4]*kernel_be[6] + D[2]*kernel_be[12]*kernel_be[14] + D[0]*kernel_be[20]*kernel_be[22]);
		Matrix[217] += detJ * (D[1]*kernel_be[12]*kernel_be[22] + D[2]*kernel_be[14]*kernel_be[20]);
		Matrix[218] += detJ * (D[1]*kernel_be[4]*kernel_be[22] + D[2]*kernel_be[6]*kernel_be[20]);
		Matrix[219] += detJ * (D[2]*kernel_be[3]*kernel_be[6] + D[2]*kernel_be[11]*kernel_be[14] + D[0]*kernel_be[19]*kernel_be[22]);
		Matrix[220] += detJ * (D[1]*kernel_be[11]*kernel_be[22] + D[2]*kernel_be[14]*kernel_be[19]);
		Matrix[221] += detJ * (D[1]*kernel_be[3]*kernel_be[22] + D[2]*kernel_be[6]*kernel_be[19]);
		Matrix[222] += detJ * (D[2]*kernel_be[2]*kernel_be[6] + D[2]*kernel_be[10]*kernel_be[14] + D[0]*kernel_be[18]*kernel_be[22]);
		Matrix[223] += detJ * (D[1]*kernel_be[10]*kernel_be[22] + D[2]*kernel_be[14]*kernel_be[18]);
		Matrix[224] += detJ * (D[1]*kernel_be[2]*kernel_be[22] + D[2]*kernel_be[6]*kernel_be[18]);
		Matrix[225] += detJ * (D[2]*kernel_be[1]*kernel_be[6] + D[2]*kernel_be[9]*kernel_be[14] + D[0]*kernel_be[17]*kernel_be[22]);
		Matrix[226] += detJ * (D[1]*kernel_be[9]*kernel_be[22] + D[2]*kernel_be[14]*kernel_be[17]);
		Matrix[227] += detJ * (D[1]*kernel_be[1]*kernel_be[22] + D[2]*kernel_be[6]*kernel_be[17]);
		Matrix[228] += detJ * (D[2]*kernel_be[0]*kernel_be[6] + D[2]*kernel_be[8]*kernel_be[14] + D[0]*kernel_be[16]*kernel_be[22]);
		Matrix[229] += detJ * (D[1]*kernel_be[8]*kernel_be[22] + D[2]*kernel_be[14]*kernel_be[16]);
		Matrix[230] += detJ * (D[1]*kernel_be[0]*kernel_be[22] + D[2]*kernel_be[6]*kernel_be[16]);
		Matrix[231] += detJ * (D[0]*kernel_be[7]*kernel_be[7] + D[2]*kernel_be[15]*kernel_be[15] + D[2]*kernel_be[23]*kernel_be[23]);
		Matrix[232] += detJ * (D[1]*kernel_be[7]*kernel_be[22] + D[2]*kernel_be[6]*kernel_be[23]);
		Matrix[233] += detJ * (D[1]*kernel_be[7]*kernel_be[14] + D[2]*kernel_be[6]*kernel_be[15]);
		Matrix[234] += detJ * (D[0]*kernel_be[6]*kernel_be[7] + D[2]*kernel_be[14]*kernel_be[15] + D[2]*kernel_be[22]*kernel_be[23]);
		Matrix[235] += detJ * (D[1]*kernel_be[7]*kernel_be[21] + D[2]*kernel_be[5]*kernel_be[23]);
		Matrix[236] += detJ * (D[1]*kernel_be[7]*kernel_be[13] + D[2]*kernel_be[5]*kernel_be[15]);
		Matrix[237] += detJ * (D[0]*kernel_be[5]*kernel_be[7] + D[2]*kernel_be[13]*kernel_be[15] + D[2]*kernel_be[21]*kernel_be[23]);
		Matrix[238] += detJ * (D[1]*kernel_be[7]*kernel_be[20] + D[2]*kernel_be[4]*kernel_be[23]);
		Matrix[239] += detJ * (D[1]*kernel_be[7]*kernel_be[12] + D[2]*kernel_be[4]*kernel_be[15]);
		Matrix[240] += detJ * (D[0]*kernel_be[4]*kernel_be[7] + D[2]*kernel_be[12]*kernel_be[15] + D[2]*kernel_be[20]*kernel_be[23]);
		Matrix[241] += detJ * (D[1]*kernel_be[7]*kernel_be[19] + D[2]*kernel_be[3]*kernel_be[23]);
		Matrix[242] += detJ * (D[1]*kernel_be[7]*kernel_be[11] + D[2]*kernel_be[3]*kernel_be[15]);
		Matrix[243] += detJ * (D[0]*kernel_be[3]*kernel_be[7] + D[2]*kernel_be[11]*kernel_be[15] + D[2]*kernel_be[19]*kernel_be[23]);
		Matrix[244] += detJ * (D[1]*kernel_be[7]*kernel_be[18] + D[2]*kernel_be[2]*kernel_be[23]);
		Matrix[245] += detJ * (D[1]*kernel_be[7]*kernel_be[10] + D[2]*kernel_be[2]*kernel_be[15]);
		Matrix[246] += detJ * (D[0]*kernel_be[2]*kernel_be[7] + D[2]*kernel_be[10]*kernel_be[15] + D[2]*kernel_be[18]*kernel_be[23]);
		Matrix[247] += detJ * (D[1]*kernel_be[7]*kernel_be[17] + D[2]*kernel_be[1]*kernel_be[23]);
		Matrix[248] += detJ * (D[1]*kernel_be[7]*kernel_be[9] + D[2]*kernel_be[1]*kernel_be[15]);
		Matrix[249] += detJ * (D[0]*kernel_be[1]*kernel_be[7] + D[2]*kernel_be[9]*kernel_be[15] + D[2]*kernel_be[17]*kernel_be[23]);
		Matrix[250] += detJ * (D[1]*kernel_be[7]*kernel_be[16] + D[2]*kernel_be[0]*kernel_be[23]);
		Matrix[251] += detJ * (D[1]*kernel_be[7]*kernel_be[8] + D[2]*kernel_be[0]*kernel_be[15]);
		Matrix[252] += detJ * (D[0]*kernel_be[0]*kernel_be[7] + D[2]*kernel_be[8]*kernel_be[15] + D[2]*kernel_be[16]*kernel_be[23]);
		Matrix[253] += detJ * (D[2]*kernel_be[7]*kernel_be[7] + D[0]*kernel_be[15]*kernel_be[15] + D[2]*kernel_be[23]*kernel_be[23]);
		Matrix[254] += detJ * (D[1]*kernel_be[7]*kernel_be[15] + D[2]*kernel_be[7]*kernel_be[15]);
		Matrix[255] += detJ * (D[1]*kernel_be[15]*kernel_be[22] + D[2]*kernel_be[14]*kernel_be[23]);
		Matrix[256] += detJ * (D[2]*kernel_be[6]*kernel_be[7] + D[0]*kernel_be[14]*kernel_be[15] + D[2]*kernel_be[22]*kernel_be[23]);
		Matrix[257] += detJ * (D[1]*kernel_be[6]*kernel_be[15] + D[2]*kernel_be[7]*kernel_be[14]);
		Matrix[258] += detJ * (D[1]*kernel_be[15]*kernel_be[21] + D[2]*kernel_be[13]*kernel_be[23]);
		Matrix[259] += detJ * (D[2]*kernel_be[5]*kernel_be[7] + D[0]*kernel_be[13]*kernel_be[15] + D[2]*kernel_be[21]*kernel_be[23]);
		Matrix[260] += detJ * (D[1]*kernel_be[5]*kernel_be[15] + D[2]*kernel_be[7]*kernel_be[13]);
		Matrix[261] += detJ * (D[1]*kernel_be[15]*kernel_be[20] + D[2]*kernel_be[12]*kernel_be[23]);
		Matrix[262] += detJ * (D[2]*kernel_be[4]*kernel_be[7] + D[0]*kernel_be[12]*kernel_be[15] + D[2]*kernel_be[20]*kernel_be[23]);
		Matrix[263] += detJ * (D[1]*kernel_be[4]*kernel_be[15] + D[2]*kernel_be[7]*kernel_be[12]);
		Matrix[264] += detJ * (D[1]*kernel_be[15]*kernel_be[19] + D[2]*kernel_be[11]*kernel_be[23]);
		Matrix[265] += detJ * (D[2]*kernel_be[3]*kernel_be[7] + D[0]*kernel_be[11]*kernel_be[15] + D[2]*kernel_be[19]*kernel_be[23]);
		Matrix[266] += detJ * (D[1]*kernel_be[3]*kernel_be[15] + D[2]*kernel_be[7]*kernel_be[11]);
		Matrix[267] += detJ * (D[1]*kernel_be[15]*kernel_be[18] + D[2]*kernel_be[10]*kernel_be[23]);
		Matrix[268] += detJ * (D[2]*kernel_be[2]*kernel_be[7] + D[0]*kernel_be[10]*kernel_be[15] + D[2]*kernel_be[18]*kernel_be[23]);
		Matrix[269] += detJ * (D[1]*kernel_be[2]*kernel_be[15] + D[2]*kernel_be[7]*kernel_be[10]);
		Matrix[270] += detJ * (D[1]*kernel_be[15]*kernel_be[17] + D[2]*kernel_be[9]*kernel_be[23]);
		Matrix[271] += detJ * (D[2]*kernel_be[1]*kernel_be[7] + D[0]*kernel_be[9]*kernel_be[15] + D[2]*kernel_be[17]*kernel_be[23]);
		Matrix[272] += detJ * (D[1]*kernel_be[1]*kernel_be[15] + D[2]*kernel_be[7]*kernel_be[9]);
		Matrix[273] += detJ * (D[1]*kernel_be[15]*kernel_be[16] + D[2]*kernel_be[8]*kernel_be[23]);
		Matrix[274] += detJ * (D[2]*kernel_be[0]*kernel_be[7] + D[0]*kernel_be[8]*kernel_be[15] + D[2]*kernel_be[16]*kernel_be[23]);
		Matrix[275] += detJ * (D[1]*kernel_be[0]*kernel_be[15] + D[2]*kernel_be[7]*kernel_be[8]);
		Matrix[276] += detJ * (D[2]*kernel_be[7]*kernel_be[7] + D[2]*kernel_be[15]*kernel_be[15] + D[0]*kernel_be[23]*kernel_be[23]);
		Matrix[277] += detJ * (D[1]*kernel_be[15]*kernel_be[23] + D[2]*kernel_be[15]*kernel_be[23]);
		Matrix[278] += detJ * (D[1]*kernel_be[7]*kernel_be[23] + D[2]*kernel_be[7]*kernel_be[23]);
		Matrix[279] += detJ * (D[2]*kernel_be[6]*kernel_be[7] + D[2]*kernel_be[14]*kernel_be[15] + D[0]*kernel_be[22]*kernel_be[23]);
		Matrix[280] += detJ * (D[1]*kernel_be[14]*kernel_be[23] + D[2]*kernel_be[15]*kernel_be[22]);
		Matrix[281] += detJ * (D[1]*kernel_be[6]*kernel_be[23] + D[2]*kernel_be[7]*kernel_be[22]);
		Matrix[282] += detJ * (D[2]*kernel_be[5]*kernel_be[7] + D[2]*kernel_be[13]*kernel_be[15] + D[0]*kernel_be[21]*kernel_be[23]);
		Matrix[283] += detJ * (D[1]*kernel_be[13]*kernel_be[23] + D[2]*kernel_be[15]*kernel_be[21]);
		Matrix[284] += detJ * (D[1]*kernel_be[5]*kernel_be[23] + D[2]*kernel_be[7]*kernel_be[21]);
		Matrix[285] += detJ * (D[2]*kernel_be[4]*kernel_be[7] + D[2]*kernel_be[12]*kernel_be[15] + D[0]*kernel_be[20]*kernel_be[23]);
		Matrix[286] += detJ * (D[1]*kernel_be[12]*kernel_be[23] + D[2]*kernel_be[15]*kernel_be[20]);
		Matrix[287] += detJ * (D[1]*kernel_be[4]*kernel_be[23] + D[2]*kernel_be[7]*kernel_be[20]);
		Matrix[288] += detJ * (D[2]*kernel_be[3]*kernel_be[7] + D[2]*kernel_be[11]*kernel_be[15] + D[0]*kernel_be[19]*kernel_be[23]);
		Matrix[289] += detJ * (D[1]*kernel_be[11]*kernel_be[23] + D[2]*kernel_be[15]*kernel_be[19]);
		Matrix[290] += detJ * (D[1]*kernel_be[3]*kernel_be[23] + D[2]*kernel_be[7]*kernel_be[19]);
		Matrix[291] += detJ * (D[2]*kernel_be[2]*kernel_be[7] + D[2]*kernel_be[10]*kernel_be[15] + D[0]*kernel_be[18]*kernel_be[23]);
		Matrix[292] += detJ * (D[1]*kernel_be[10]*kernel_be[23] + D[2]*kernel_be[15]*kernel_be[18]);
		Matrix[293] += detJ * (D[1]*kernel_be[2]*kernel_be[23] + D[2]*kernel_be[7]*kernel_be[18]);
		Matrix[294] += detJ * (D[2]*kernel_be[1]*kernel_be[7] + D[2]*kernel_be[9]*kernel_be[15] + D[0]*kernel_be[17]*kernel_be[23]);
		Matrix[295] += detJ * (D[1]*kernel_be[9]*kernel_be[23] + D[2]*kernel_be[15]*kernel_be[17]);
		Matrix[296] += detJ * (D[1]*kernel_be[1]*kernel_be[23] + D[2]*kernel_be[7]*kernel_be[17]);
		Matrix[297] += detJ * (D[2]*kernel_be[0]*kernel_be[7] + D[2]*kernel_be[8]*kernel_be[15] + D[0]*kernel_be[16]*kernel_be[23]);
		Matrix[298] += detJ * (D[1]*kernel_be[8]*kernel_be[23] + D[2]*kernel_be[15]*kernel_be[16]);
		Matrix[299] += detJ * (D[1]*kernel_be[0]*kernel_be[23] + D[2]*kernel_be[7]*kernel_be[16]);
	}
}

void CH8::ElementTangentStiffness(double *Matrix)
{
    // 1. 初始化单元切线刚度矩阵为 0
    // 对于 8节点 x 3自由度 = 24，其 1D 压缩矩阵大小为 24*25/2 = 300
    clear(Matrix, SizeOfStiffnessMatrix());

    // 2. 循环 8 个 Gauss 积分点，使用预计算的几何量
    for (unsigned p = 0; p < 8; p++)
    {
        // 从缓存读取预计算的 kernel_be 和 detJ
        double kernel_be[24];
        memcpy(kernel_be, m_kernel_be[p], 24 * sizeof(double));
        double detJ = m_detJ[p];

        // --- 从 kernel_be 组装 B 矩阵 (6 x 24) ---
        double B[6][24] = {0.0};
        for (int i = 0; i < 8; i++)
        {
            int col_u = i * 3;
            int col_v = i * 3 + 1;
            int col_w = i * 3 + 2;

            double dN_dx = kernel_be[i];
            double dN_dy = kernel_be[i + 8];
            double dN_dz = kernel_be[i + 16];

            // 正应变
            B[0][col_u] = dN_dx;
            B[1][col_v] = dN_dy;
            B[2][col_w] = dN_dz;

            // 工程剪切应变 (Voigt 顺序 xy, yz, zx)
            B[3][col_u] = dN_dy; B[3][col_v] = dN_dx;
            B[4][col_v] = dN_dz; B[4][col_w] = dN_dy;
            B[5][col_u] = dN_dz; B[5][col_w] = dN_dx;
        }

        // --- 获取当前积分点的弹塑性切线刚度矩阵 Dep ---
        double Dep[36] = {0.0};
        ElementMaterial_->GetTangentStiffness(m_States[p], Dep);

        // --- K_e += B^T * Dep * B * detJ ---
        for (int j = 0; j < 24; j++)
        {
            for (int i = 0; i <= j; i++)
            {
                double K_ij = 0.0;
                for (int m = 0; m < 6; m++) {
                    for (int n = 0; n < 6; n++) {
                        K_ij += B[m][i] * Dep[m * 6 + n] * B[n][j];
                    }
                }
                int index = j * (j + 1) / 2 + (j - i);
                Matrix[index] += K_ij * detJ;
            }
        }
    }
}

void CH8::ElementStress(double *stress, double *Displacement)
{
		// Get nodal displacements [LM can be used here]
	double Disp[24];
	for (unsigned int i = 0; i < 24; i++)
	{
		if (LocationMatrix_[i])
			Disp[i] = Displacement[LocationMatrix_[i]-1];
		else
			Disp[i] = 0.0;
	}

	// Construct constitutive matrix
	CH8Material* material = static_cast<CH8Material*>(ElementMaterial_);	// Pointer to material of the element
	double v = material->nu;
	double k = material->E * (1-v)/(1+v)/(1-2*v);
	double D[3];
	D[0] = k;
	D[1] = k * v / (1 - v);
	D[2] = k * (1 - 2 * v) / 2.0 / (1 - v);

	// Construct coordinate matrix
	double COORXYZ[24];
	for (unsigned int i=0;i<8;i++)
	{
		for (unsigned int j=0;j<3;j++)
		{
			COORXYZ[3 * i + j]=nodes_[i]->XYZ[j];
		}
	}

	// Construct Jacobi matrix
	const double xi8[8] = { 0.577350269189626 , 0.577350269189626 ,-0.577350269189626 ,-0.577350269189626 , 0.577350269189626 ,0.577350269189626 ,-0.577350269189626 ,-0.577350269189626 };
	const double eta8[8] = { -0.577350269189626 , 0.577350269189626 , 0.577350269189626 ,-0.577350269189626 ,-0.577350269189626 ,0.577350269189626 , 0.577350269189626 ,-0.577350269189626 };
	const double zeta8[8] = { -0.577350269189626 ,-0.577350269189626 ,-0.577350269189626 ,-0.577350269189626 , 0.577350269189626 ,0.577350269189626 , 0.577350269189626 , 0.577350269189626 };

	double stressXYZ[6][8];	// 8 gauss points, 6 stress components
	for (unsigned p = 0; p < 8; p++)
	{
		double xi   = xi8[p];
		double eta  = eta8[p];
		double zeta = zeta8[p];

		double GN[12];
		GN[0] = (1-eta)*(1-zeta) / 8.0;
		GN[1] = (1+eta)*(1-zeta) / 8.0;
		GN[2] = (1-eta)*(1+zeta) / 8.0;
		GN[3] = (1+eta)*(1+zeta) / 8.0;
		GN[4] = (1+xi)*(1-zeta) / 8.0;
		GN[5] = (1-xi)*(1-zeta) / 8.0;
		GN[6] = (1+xi)*(1+zeta) / 8.0;
		GN[7] = (1-xi)*(1+zeta) / 8.0;
		GN[8] = (1+xi)*(1-eta) / 8.0;
		GN[9] = (1+xi)*(1+eta) / 8.0;
		GN[10] = (1-xi)*(1+eta) / 8.0;
		GN[11] = (1-xi)*(1-eta) / 8.0;

		double J[9];
		J[0] = COORXYZ[0] * GN[0] + COORXYZ[3] * GN[1] - COORXYZ[6] * GN[1] - COORXYZ[9] * GN[0] + COORXYZ[12] * GN[2] + COORXYZ[15] * GN[3] - COORXYZ[18] * GN[3] - COORXYZ[21] * GN[2];
		J[1] = -COORXYZ[0] * GN[4] + COORXYZ[3] * GN[4] + COORXYZ[6] * GN[5] - COORXYZ[9] * GN[5] - COORXYZ[12] * GN[6] + COORXYZ[15] * GN[6] + COORXYZ[18] * GN[7] - COORXYZ[21] * GN[7];
		J[2] = -COORXYZ[0] * GN[8] - COORXYZ[3] * GN[9] - COORXYZ[6] * GN[10] - COORXYZ[9] * GN[11] + COORXYZ[12] * GN[8] + COORXYZ[15] * GN[9] + COORXYZ[18] * GN[10] + COORXYZ[21] * GN[11];
		J[3] = COORXYZ[1] * GN[0] + COORXYZ[4] * GN[1] - COORXYZ[7] * GN[1] - COORXYZ[10] * GN[0] + COORXYZ[13] * GN[2] + COORXYZ[16] * GN[3] - COORXYZ[19] * GN[3] - COORXYZ[22] * GN[2];
		J[4] = -COORXYZ[1] * GN[4] + COORXYZ[4] * GN[4] + COORXYZ[7] * GN[5] - COORXYZ[10] * GN[5] - COORXYZ[13] * GN[6] + COORXYZ[16] * GN[6] + COORXYZ[19] * GN[7] - COORXYZ[22] * GN[7];
		J[5] = -COORXYZ[1] * GN[8] - COORXYZ[4] * GN[9] - COORXYZ[7] * GN[10] - COORXYZ[10] * GN[11] + COORXYZ[13] * GN[8] + COORXYZ[16] * GN[9] + COORXYZ[19] * GN[10] + COORXYZ[22] * GN[11];
		J[6] = COORXYZ[2] * GN[0] + COORXYZ[5] * GN[1] - COORXYZ[8] * GN[1] - COORXYZ[11] * GN[0] + COORXYZ[14] * GN[2] + COORXYZ[17] * GN[3] - COORXYZ[20] * GN[3] - COORXYZ[23] * GN[2];
		J[7] = -COORXYZ[2] * GN[4] + COORXYZ[5] * GN[4] + COORXYZ[8] * GN[5] - COORXYZ[11] * GN[5] - COORXYZ[14] * GN[6] + COORXYZ[17] * GN[6] + COORXYZ[20] * GN[7] - COORXYZ[23] * GN[7];
		J[8] = -COORXYZ[2] * GN[8] - COORXYZ[5] * GN[9] - COORXYZ[8] * GN[10] - COORXYZ[11] * GN[11] + COORXYZ[14] * GN[8] + COORXYZ[17] * GN[9] + COORXYZ[20] * GN[10] + COORXYZ[23] * GN[11];

		double detJ = J[0]*J[4]*J[8] - J[0]*J[5]*J[7] - J[1]*J[3]*J[8] + J[1]*J[5]*J[6] + J[2]*J[3]*J[7] - J[2]*J[4]*J[6];

		double invJ[9];
		invJ[0] = (J[4]*J[8]-J[5]*J[7])/detJ;
		invJ[1] = -(J[1]*J[8]-J[2]*J[7])/detJ;
		invJ[2] = (J[1]*J[5]-J[2]*J[4])/detJ;
		invJ[3] = -(J[3]*J[8]-J[5]*J[6])/detJ;
		invJ[4] = (J[0]*J[8]-J[2]*J[6])/detJ;
		invJ[5] = -(J[0]*J[5]-J[2]*J[3])/detJ;
		invJ[6] = (J[3]*J[7]-J[4]*J[6])/detJ;
		invJ[7] = -(J[0]*J[7]-J[1]*J[6])/detJ;
		invJ[8] = (J[0]*J[4]-J[1]*J[3])/detJ;

		double kerB[24];
		kerB[0] = GN[0] * invJ[0] - GN[4] * invJ[3] - GN[8] * invJ[6];
		kerB[1] = GN[0] * invJ[1] - GN[4] * invJ[4] - GN[8] * invJ[7];
		kerB[2] = GN[0] * invJ[2] - GN[4] * invJ[5] - GN[8] * invJ[8];
		kerB[3] = GN[1] * invJ[0] + GN[4] * invJ[3] - GN[9] * invJ[6];
		kerB[4] = GN[1] * invJ[1] + GN[4] * invJ[4] - GN[9] * invJ[7];
		kerB[5] = GN[1] * invJ[2] + GN[4] * invJ[5] - GN[9] * invJ[8];
		kerB[6] = -GN[1] * invJ[0] + GN[5] * invJ[3] - GN[10] * invJ[6];
		kerB[7] = -GN[1] * invJ[1] + GN[5] * invJ[4] - GN[10] * invJ[7];
		kerB[8] = -GN[1] * invJ[2] + GN[5] * invJ[5] - GN[10] * invJ[8];
		kerB[9] = -GN[0] * invJ[0] - GN[5] * invJ[3] - GN[11] * invJ[6];
		kerB[10] = -GN[0] * invJ[1] - GN[5] * invJ[4] - GN[11] * invJ[7];
		kerB[11] = -GN[0] * invJ[2] - GN[5] * invJ[5] - GN[11] * invJ[8];
		kerB[12] = GN[2] * invJ[0] - GN[6] * invJ[3] + GN[8] * invJ[6];
		kerB[13] = GN[2] * invJ[1] - GN[6] * invJ[4] + GN[8] * invJ[7];
		kerB[14] = GN[2] * invJ[2] - GN[6] * invJ[5] + GN[8] * invJ[8];
		kerB[15] = GN[3] * invJ[0] + GN[6] * invJ[3] + GN[9] * invJ[6];
		kerB[16] = GN[3] * invJ[1] + GN[6] * invJ[4] + GN[9] * invJ[7];
		kerB[17] = GN[3] * invJ[2] + GN[6] * invJ[5] + GN[9] * invJ[8];
		kerB[18] = -GN[3] * invJ[0] + GN[7] * invJ[3] + GN[10] * invJ[6];
		kerB[19] = -GN[3] * invJ[1] + GN[7] * invJ[4] + GN[10] * invJ[7];
		kerB[20] = -GN[3] * invJ[2] + GN[7] * invJ[5] + GN[10] * invJ[8];
		kerB[21] = -GN[2] * invJ[0] - GN[7] * invJ[3] + GN[11] * invJ[6];
		kerB[22] = -GN[2] * invJ[1] - GN[7] * invJ[4] + GN[11] * invJ[7];
		kerB[23] = -GN[2] * invJ[2] - GN[7] * invJ[5] + GN[11] * invJ[8];

		stressXYZ[0][p] = D[0] * Disp[0] * kerB[0] + D[1] * Disp[1] * kerB[1] + D[1] * Disp[2] * kerB[2] + D[0] * Disp[3] * kerB[3] + D[1] * Disp[4] * kerB[4] + D[1] * Disp[5] * kerB[5] + D[0] * Disp[6] * kerB[6] + D[1] * Disp[7] * kerB[7] + D[1] * Disp[8] * kerB[8] + D[0] * Disp[9] * kerB[9] + D[1] * Disp[10] * kerB[10] + D[1] * Disp[11] * kerB[11] + D[0] * Disp[12] * kerB[12] + D[1] * Disp[13] * kerB[13] + D[1] * Disp[14] * kerB[14] + D[0] * Disp[15] * kerB[15] + D[1] * Disp[16] * kerB[16] + D[1] * Disp[17] * kerB[17] + D[0] * Disp[18] * kerB[18] + D[1] * Disp[19] * kerB[19] + D[1] * Disp[20] * kerB[20] + D[0] * Disp[21] * kerB[21] + D[1] * Disp[22] * kerB[22] + D[1] * Disp[23] * kerB[23];
		stressXYZ[1][p] = D[1] * Disp[0] * kerB[0] + D[0] * Disp[1] * kerB[1] + D[1] * Disp[2] * kerB[2] + D[1] * Disp[3] * kerB[3] + D[0] * Disp[4] * kerB[4] + D[1] * Disp[5] * kerB[5] + D[1] * Disp[6] * kerB[6] + D[0] * Disp[7] * kerB[7] + D[1] * Disp[8] * kerB[8] + D[1] * Disp[9] * kerB[9] + D[0] * Disp[10] * kerB[10] + D[1] * Disp[11] * kerB[11] + D[1] * Disp[12] * kerB[12] + D[0] * Disp[13] * kerB[13] + D[1] * Disp[14] * kerB[14] + D[1] * Disp[15] * kerB[15] + D[0] * Disp[16] * kerB[16] + D[1] * Disp[17] * kerB[17] + D[1] * Disp[18] * kerB[18] + D[0] * Disp[19] * kerB[19] + D[1] * Disp[20] * kerB[20] + D[1] * Disp[21] * kerB[21] + D[0] * Disp[22] * kerB[22] + D[1] * Disp[23] * kerB[23];
		stressXYZ[2][p] = D[1] * Disp[0] * kerB[0] + D[1] * Disp[1] * kerB[1] + D[0] * Disp[2] * kerB[2] + D[1] * Disp[3] * kerB[3] + D[1] * Disp[4] * kerB[4] + D[0] * Disp[5] * kerB[5] + D[1] * Disp[6] * kerB[6] + D[1] * Disp[7] * kerB[7] + D[0] * Disp[8] * kerB[8] + D[1] * Disp[9] * kerB[9] + D[1] * Disp[10] * kerB[10] + D[0] * Disp[11] * kerB[11] + D[1] * Disp[12] * kerB[12] + D[1] * Disp[13] * kerB[13] + D[0] * Disp[14] * kerB[14] + D[1] * Disp[15] * kerB[15] + D[1] * Disp[16] * kerB[16] + D[0] * Disp[17] * kerB[17] + D[1] * Disp[18] * kerB[18] + D[1] * Disp[19] * kerB[19] + D[0] * Disp[20] * kerB[20] + D[1] * Disp[21] * kerB[21] + D[1] * Disp[22] * kerB[22] + D[0] * Disp[23] * kerB[23];
		stressXYZ[3][p] = D[2] * Disp[0] * kerB[1] + D[2] * Disp[1] * kerB[0] + D[2] * Disp[3] * kerB[4] + D[2] * Disp[4] * kerB[3] + D[2] * Disp[6] * kerB[7] + D[2] * Disp[7] * kerB[6] + D[2] * Disp[9] * kerB[10] + D[2] * Disp[10] * kerB[9] + D[2] * Disp[12] * kerB[13] + D[2] * Disp[13] * kerB[12] + D[2] * Disp[15] * kerB[16] + D[2] * Disp[16] * kerB[15] + D[2] * Disp[18] * kerB[19] + D[2] * Disp[19] * kerB[18] + D[2] * Disp[21] * kerB[22] + D[2] * Disp[22] * kerB[21];
		stressXYZ[4][p] = D[2] * Disp[1] * kerB[2] + D[2] * Disp[2] * kerB[1] + D[2] * Disp[4] * kerB[5] + D[2] * Disp[5] * kerB[4] + D[2] * Disp[7] * kerB[8] + D[2] * Disp[8] * kerB[7] + D[2] * Disp[10] * kerB[11] + D[2] * Disp[11] * kerB[10] + D[2] * Disp[13] * kerB[14] + D[2] * Disp[14] * kerB[13] + D[2] * Disp[16] * kerB[17] + D[2] * Disp[17] * kerB[16] + D[2] * Disp[19] * kerB[20] + D[2] * Disp[20] * kerB[19] + D[2] * Disp[22] * kerB[23] + D[2] * Disp[23] * kerB[22];
		stressXYZ[5][p] = D[2] * Disp[0] * kerB[2] + D[2] * Disp[2] * kerB[0] + D[2] * Disp[3] * kerB[5] + D[2] * Disp[5] * kerB[3] + D[2] * Disp[6] * kerB[8] + D[2] * Disp[8] * kerB[6] + D[2] * Disp[9] * kerB[11] + D[2] * Disp[11] * kerB[9] + D[2] * Disp[12] * kerB[14] + D[2] * Disp[14] * kerB[12] + D[2] * Disp[15] * kerB[17] + D[2] * Disp[17] * kerB[15] + D[2] * Disp[18] * kerB[20] + D[2] * Disp[20] * kerB[18] + D[2] * Disp[21] * kerB[23] + D[2] * Disp[23] * kerB[21];
	}

	// stress recovery for stress on nodes
	double interpo[4] = {2.549038105676658, -0.683012701892219, 0.183012701892219, -0.049038105676658};
	double recovery[8];
	for (unsigned i = 0; i < 6; i++)
	{
		recovery[0] = interpo[0]*stressXYZ[i][0] + interpo[1]*stressXYZ[i][1] + interpo[1]*stressXYZ[i][3] + interpo[2]*stressXYZ[i][2] + interpo[1]*stressXYZ[i][4] + interpo[2]*stressXYZ[i][5] + interpo[2]*stressXYZ[i][7] + interpo[3]*stressXYZ[i][6];
		recovery[1] = interpo[0]*stressXYZ[i][1] + interpo[1]*stressXYZ[i][0] + interpo[1]*stressXYZ[i][2] + interpo[2]*stressXYZ[i][3] + interpo[1]*stressXYZ[i][5] + interpo[2]*stressXYZ[i][4] + interpo[2]*stressXYZ[i][6] + interpo[3]*stressXYZ[i][7];
		recovery[2] = interpo[0]*stressXYZ[i][2] + interpo[1]*stressXYZ[i][1] + interpo[2]*stressXYZ[i][0] + interpo[1]*stressXYZ[i][3] + interpo[1]*stressXYZ[i][6] + interpo[2]*stressXYZ[i][5] + interpo[3]*stressXYZ[i][4] + interpo[2]*stressXYZ[i][7];
		recovery[3] = interpo[1]*stressXYZ[i][0] + interpo[0]*stressXYZ[i][3] + interpo[1]*stressXYZ[i][2] + interpo[2]*stressXYZ[i][1] + interpo[2]*stressXYZ[i][4] + interpo[1]*stressXYZ[i][7] + interpo[2]*stressXYZ[i][6] + interpo[3]*stressXYZ[i][5];
		recovery[4] = interpo[1]*stressXYZ[i][0] + interpo[2]*stressXYZ[i][1] + interpo[0]*stressXYZ[i][4] + interpo[2]*stressXYZ[i][3] + interpo[3]*stressXYZ[i][2] + interpo[1]*stressXYZ[i][5] + interpo[1]*stressXYZ[i][7] + interpo[2]*stressXYZ[i][6];
		recovery[5] = interpo[1]*stressXYZ[i][1] + interpo[2]*stressXYZ[i][0] + interpo[2]*stressXYZ[i][2] + interpo[0]*stressXYZ[i][5] + interpo[1]*stressXYZ[i][4] + interpo[3]*stressXYZ[i][3] + interpo[1]*stressXYZ[i][6] + interpo[2]*stressXYZ[i][7];
		recovery[6] = interpo[1]*stressXYZ[i][2] + interpo[2]*stressXYZ[i][1] + interpo[3]*stressXYZ[i][0] + interpo[2]*stressXYZ[i][3] + interpo[0]*stressXYZ[i][6] + interpo[1]*stressXYZ[i][5] + interpo[2]*stressXYZ[i][4] + interpo[1]*stressXYZ[i][7];
		recovery[7] = interpo[2]*stressXYZ[i][0] + interpo[1]*stressXYZ[i][3] + interpo[2]*stressXYZ[i][2] + interpo[3]*stressXYZ[i][1] + interpo[1]*stressXYZ[i][4] + interpo[0]*stressXYZ[i][7] + interpo[1]*stressXYZ[i][6] + interpo[2]*stressXYZ[i][5];
		for (unsigned j = 0; j < 8; j++)
		{
			stress[6 * j + i] = recovery[j];
		}
	}
}

void CH8::ElementStress(double *stress, double *Displacement, double *GaussPosition, double *GaussDisplacements, double *weights)
{
}

void CH8::ElementInternalForce(double *f_int, double *Displacement)
{
    // 1. 初始化单元内力向量为 0
    clear(f_int, 24);

    // 2. 提取当前单元 24 个局部自由度对应的最新总位移
    double Disp[24];
    for (unsigned int i = 0; i < 24; i++)
    {
        if (LocationMatrix_[i])
            Disp[i] = Displacement[LocationMatrix_[i] - 1];
        else
            Disp[i] = 0.0;
    }

    // 3. 循环 8 个 Gauss 积分点，使用预计算的几何量
    for (unsigned p = 0; p < 8; p++)
    {
        // 从缓存读取预计算的 kernel_be 和 detJ
        double kernel_be[24];
        memcpy(kernel_be, m_kernel_be[p], 24 * sizeof(double));
        double detJ = m_detJ[p];

        // --- 从 kernel_be 组装 B 矩阵 (6 x 24) ---
        double B[6][24] = {0.0};
        for (int i = 0; i < 8; i++)
        {
            int col_u = i * 3;
            int col_v = i * 3 + 1;
            int col_w = i * 3 + 2;

            double dN_dx = kernel_be[i];
            double dN_dy = kernel_be[i + 8];
            double dN_dz = kernel_be[i + 16];

            // 正应变
            B[0][col_u] = dN_dx;
            B[1][col_v] = dN_dy;
            B[2][col_w] = dN_dz;

            // 工程剪切应变 (Voigt 顺序 xy, yz, zx)
            B[3][col_u] = dN_dy; B[3][col_v] = dN_dx;
            B[4][col_v] = dN_dz; B[4][col_w] = dN_dy;
            B[5][col_u] = dN_dz; B[5][col_w] = dN_dx;
        }

        // --- 计算当前积分点的总物理应变 (eps = B * Disp) ---
        double strain[6] = {0.0};
        for (int m = 0; m < 6; m++) {
            for (int n = 0; n < 24; n++) {
                strain[m] += B[m][n] * Disp[n];
            }
        }

        // 保存当前应变到 trial 状态
        for (int i = 0; i < 6; i++)
            m_States[p].strain_trial[i] = strain[i];

        // --- 核心本构调用 (从 Material 获取更新后的真实应力 sigma) ---
        double sigma[6] = {0.0};
        ElementMaterial_->ReturnMapping(strain, m_States[p], sigma, m_States[p]);

        // --- f_int += B^T * sigma * detJ ---
        for (int i = 0; i < 24; i++)
        {
            double f_i_gauss = 0.0;
            for (int m = 0; m < 6; m++)
            {
                f_i_gauss += B[m][i] * sigma[m];
            }
            f_int[i] += f_i_gauss * detJ;
        }
    }
}

void CH8::ElementPostInfo(double *stress, double *Displacement, double *PrePositions, double *PostPositions)
{

}

void CH8::ElementCommitState()
{
	// 遍历单元内部的 8 个高斯积分点
    for (unsigned int p = 0; p < 8; p++)
    {
        // 将当前载荷步收敛后的 trial 状态提交为 converged 状态
        for (int i = 0; i < 6; i++) {
            m_States[p].stress_converged[i] = m_States[p].stress_trial[i];
            m_States[p].strain_converged[i] = m_States[p].strain_trial[i];
        }
        m_States[p].alpha_converged = m_States[p].alpha_trial;
    }
}

void CH8::GetAveragedConvergedStress(double* stress_avg)
{
    // 平均 8 个 Gauss 积分点的 converged 应力
    for (int i = 0; i < 6; i++) {
        stress_avg[i] = 0.0;
        for (int p = 0; p < 8; p++) {
            stress_avg[i] += m_States[p].stress_converged[i];
        }
        stress_avg[i] /= 8.0;
    }
}

double CH8::GetAveragedEquivalentPlasticStrain()
{
    double alpha_avg = 0.0;
    for (int p = 0; p < 8; p++) {
        alpha_avg += m_States[p].alpha_converged;
    }
    return alpha_avg / 8.0;
}
