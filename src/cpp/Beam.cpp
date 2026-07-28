/******************************
 * Author: gymcontento herry996341591@gmail.com
 * Date: 2026-05-24 16:32:06
 * LastEditors: gymcontento herry996341591@gmail.com
 * LastEditTime: 2026-05-26 16:02:59
 * FilePath: \STAPpp\src\cpp\Beam.cpp
 * Description: 
 * 
 * Copyright (c) 2026 by ${git_name_email}, All Rights Reserved. 
 ******************************/
#include <cfloat>
#include "Beam.h"

CBeam::CBeam()
{
    NEN_ = 2; // Each element has 2 nodes
    nodes_ = new CNode*[NEN_];

    ND_ = 12;
    LocationMatrix_ = new unsigned int[ND_];

    ElementMaterial_ = nullptr;
}

CBeam::~CBeam(){}

bool CBeam::Read(ifstream &Input, CMaterial *MaterialSets, CNode *NodeList)
{
	unsigned int MSet;	// Material property set number
	unsigned int N1, N2;	// Left node number and right node number

	Input >> N1 >> N2 >> MSet;
    ElementMaterial_ = dynamic_cast<CBeamMaterial*>(MaterialSets) + MSet - 1;
	nodes_[0] = &NodeList[N1 - 1];
	nodes_[1] = &NodeList[N2 - 1];

	return true;
}

void CBeam::Write(COutputter &output)
{
    output << setw(11) << nodes_[0]->NodeNumber
            << setw(9) << nodes_[1]->NodeNumber << setw(12) << ElementMaterial_->nset << endl;
}

void CBeam::GenerateLocationMatrix()
{
    unsigned int i = 0;
    for (unsigned int N = 0; N < NEN_; N++)
    {
        for (unsigned int D = 0; D < 6; D++)
        {
            LocationMatrix_[i++] = nodes_[N]->bcode[D];
        }
    }
}

void CBeam::ElementStiffness(double *Matrix)
{
    clear(Matrix, SizeOfStiffnessMatrix());

// Calculate the Vector and the length of the beam element
// 建立局部坐标系，先在局部坐标系计算刚度矩阵
    double i[3];
    for (unsigned int D = 0; D < 3; D++)
        i[D] = nodes_[1]->XYZ[D] - nodes_[0]->XYZ[D];
    double L = sqrt(i[0] * i[0] + i[1] * i[1] + i[2] * i[2]);
    i[0] = i[0] / L;
    i[1] = i[1] / L;
    i[2] = i[2] / L;
    
    const CBeamMaterial& material =
        static_cast<CBeamMaterial&>(*ElementMaterial_); // Pointer to material of the element
    double j[3];
    j[0] = material.n1;
    j[1] = material.n2;
    j[2] = material.n3;

    double k[3];
    k[0] = i[1]*j[2] - i[2]*j[1];
    k[1] = i[2]*j[0] - i[0]*j[2];
    k[2] = i[0]*j[1] - i[1]*j[0];

// 材料系数
    double E = material.E;
    double nu = material.nu;
    double A = material.Area;
    double Iy = material.Iy;
    double Iz = material.Iz;
    double Ip = material.Ip;
    
    double c1 = (A*E)/L;
    double c2 = (12.0*E*Iz)/(L * L * L);
    double c3 = (6.0*E*Iz)/(L * L);
    double c4 = (12.0*E*Iy)/(L * L * L);
    double c5 = (6.0*E*Iy)/(L * L);
    double c6 = (E*Ip)/(2.0*L*(nu + 1));
    double c7 = (4.0*E*Iy)/L;
    double c8 = (2.0*E*Iy)/L;
    double c9 = (4.0*E*Iz)/L;
    double c10 = (2.0*E*Iz)/L;

    Matrix[0] = c1*i[0]*i[0] + c2*j[0]*j[0] + c4*k[0]*k[0];
    Matrix[1] = c1*i[1]*i[1] + c2*j[1]*j[1] + c4*k[1]*k[1];
    Matrix[2] = c1*i[0]*i[1] + c2*j[0]*j[1] + c4*k[0]*k[1];
    Matrix[3] = c1*i[2]*i[2] + c2*j[2]*j[2] + c4*k[2]*k[2];
    Matrix[4] = c1*i[1]*i[2] + c2*j[1]*j[2] + c4*k[1]*k[2];
    Matrix[5] = c1*i[0]*i[2] + c2*j[0]*j[2] + c4*k[0]*k[2];
    Matrix[6] = c6*i[0]*i[0] + c7*j[0]*j[0] + c9*k[0]*k[0];
    Matrix[7] = c3*j[2]*k[0] - c5*j[0]*k[2];
    Matrix[8] = c3*j[1]*k[0] - c5*j[0]*k[1];
    Matrix[9] = c3*j[0]*k[0] - c5*j[0]*k[0];
    Matrix[10] = c6*i[1]*i[1] + c7*j[1]*j[1] + c9*k[1]*k[1];
    Matrix[11] = c6*i[0]*i[1] + c7*j[0]*j[1] + c9*k[0]*k[1];
    Matrix[12] = c3*j[2]*k[1] - c5*j[1]*k[2];
    Matrix[13] = c3*j[1]*k[1] - c5*j[1]*k[1];
    Matrix[14] = c3*j[0]*k[1] - c5*j[1]*k[0];
    Matrix[15] = c6*i[2]*i[2] + c7*j[2]*j[2] + c9*k[2]*k[2];
    Matrix[16] = c6*i[1]*i[2] + c7*j[1]*j[2] + c9*k[1]*k[2];
    Matrix[17] = c6*i[0]*i[2] + c7*j[0]*j[2] + c9*k[0]*k[2];
    Matrix[18] = c3*j[2]*k[2] - c5*j[2]*k[2];
    Matrix[19] = c3*j[1]*k[2] - c5*j[2]*k[1];
    Matrix[20] = c3*j[0]*k[2] - c5*j[2]*k[0];
    Matrix[21] = c1*i[0]*i[0] + c2*j[0]*j[0] + c4*k[0]*k[0];
    Matrix[22] = c5*j[2]*k[0] - c3*j[0]*k[2];
    Matrix[23] = c5*j[1]*k[0] - c3*j[0]*k[1];
    Matrix[24] = c5*j[0]*k[0] - c3*j[0]*k[0];
    Matrix[25] = - c1*i[0]*i[2] - c2*j[0]*j[2] - c4*k[0]*k[2];
    Matrix[26] = - c1*i[0]*i[1] - c2*j[0]*j[1] - c4*k[0]*k[1];
    Matrix[27] = - c1*i[0]*i[0] - c2*j[0]*j[0] - c4*k[0]*k[0];
    Matrix[28] = c1*i[1]*i[1] + c2*j[1]*j[1] + c4*k[1]*k[1];
    Matrix[29] = c1*i[0]*i[1] + c2*j[0]*j[1] + c4*k[0]*k[1];
    Matrix[30] = c5*j[2]*k[1] - c3*j[1]*k[2];
    Matrix[31] = c5*j[1]*k[1] - c3*j[1]*k[1];
    Matrix[32] = c5*j[0]*k[1] - c3*j[1]*k[0];
    Matrix[33] = - c1*i[1]*i[2] - c2*j[1]*j[2] - c4*k[1]*k[2];
    Matrix[34] = - c1*i[1]*i[1] - c2*j[1]*j[1] - c4*k[1]*k[1];
    Matrix[35] = - c1*i[0]*i[1] - c2*j[0]*j[1] - c4*k[0]*k[1];
    Matrix[36] = c1*i[2]*i[2] + c2*j[2]*j[2] + c4*k[2]*k[2];
    Matrix[37] = c1*i[1]*i[2] + c2*j[1]*j[2] + c4*k[1]*k[2];
    Matrix[38] = c1*i[0]*i[2] + c2*j[0]*j[2] + c4*k[0]*k[2];
    Matrix[39] = c5*j[2]*k[2] - c3*j[2]*k[2];
    Matrix[40] = c5*j[1]*k[2] - c3*j[2]*k[1];
    Matrix[41] = c5*j[0]*k[2] - c3*j[2]*k[0];
    Matrix[42] = - c1*i[2]*i[2] - c2*j[2]*j[2] - c4*k[2]*k[2];
    Matrix[43] = - c1*i[1]*i[2] - c2*j[1]*j[2] - c4*k[1]*k[2];
    Matrix[44] = - c1*i[0]*i[2] - c2*j[0]*j[2] - c4*k[0]*k[2];
    Matrix[45] = c6*i[0]*i[0] + c7*j[0]*j[0] + c9*k[0]*k[0];
    Matrix[46] = c5*j[0]*k[2] - c3*j[2]*k[0];
    Matrix[47] = c5*j[0]*k[1] - c3*j[1]*k[0];
    Matrix[48] = c5*j[0]*k[0] - c3*j[0]*k[0];
    Matrix[49] = c8*j[0]*j[2] - c6*i[0]*i[2] + c10*k[0]*k[2];
    Matrix[50] = c8*j[0]*j[1] - c6*i[0]*i[1] + c10*k[0]*k[1];
    Matrix[51] = c8*j[0]*j[0] - c6*i[0]*i[0] + c10*k[0]*k[0];
    Matrix[52] = c3*j[2]*k[0] - c5*j[0]*k[2];
    Matrix[53] = c3*j[1]*k[0] - c5*j[0]*k[1];
    Matrix[54] = c3*j[0]*k[0] - c5*j[0]*k[0];
    Matrix[55] = c6*i[1]*i[1] + c7*j[1]*j[1] + c9*k[1]*k[1];
    Matrix[56] = c6*i[0]*i[1] + c7*j[0]*j[1] + c9*k[0]*k[1];
    Matrix[57] = c5*j[1]*k[2] - c3*j[2]*k[1];
    Matrix[58] = c5*j[1]*k[1] - c3*j[1]*k[1];
    Matrix[59] = c5*j[1]*k[0] - c3*j[0]*k[1];
    Matrix[60] = c8*j[1]*j[2] - c6*i[1]*i[2] + c10*k[1]*k[2];
    Matrix[61] = c8*j[1]*j[1] - c6*i[1]*i[1] + c10*k[1]*k[1];
    Matrix[62] = c8*j[0]*j[1] - c6*i[0]*i[1] + c10*k[0]*k[1];
    Matrix[63] = c3*j[2]*k[1] - c5*j[1]*k[2];
    Matrix[64] = c3*j[1]*k[1] - c5*j[1]*k[1];
    Matrix[65] = c3*j[0]*k[1] - c5*j[1]*k[0];
    Matrix[66] = c6*i[2]*i[2] + c7*j[2]*j[2] + c9*k[2]*k[2];
    Matrix[67] = c6*i[1]*i[2] + c7*j[1]*j[2] + c9*k[1]*k[2];
    Matrix[68] = c6*i[0]*i[2] + c7*j[0]*j[2] + c9*k[0]*k[2];
    Matrix[69] = c5*j[2]*k[2] - c3*j[2]*k[2];
    Matrix[70] = c5*j[2]*k[1] - c3*j[1]*k[2];
    Matrix[71] = c5*j[2]*k[0] - c3*j[0]*k[2];
    Matrix[72] = c8*j[2]*j[2] - c6*i[2]*i[2] + c10*k[2]*k[2];
    Matrix[73] = c8*j[1]*j[2] - c6*i[1]*i[2] + c10*k[1]*k[2];
    Matrix[74] = c8*j[0]*j[2] - c6*i[0]*i[2] + c10*k[0]*k[2];
    Matrix[75] = c3*j[2]*k[2] - c5*j[2]*k[2];
    Matrix[76] = c3*j[1]*k[2] - c5*j[2]*k[1];
    Matrix[77] = c3*j[0]*k[2] - c5*j[2]*k[0];
}

void CBeam::ElementStress(double *stress, double *Displacement)
{
    // 建立局部坐标系，先在局部坐标系计算刚度矩阵
    double i[3];
    for (unsigned int D = 0; D < 3; D++)
        i[D] = nodes_[1]->XYZ[D] - nodes_[0]->XYZ[D];
    double L = sqrt(i[0] * i[0] + i[1] * i[1] + i[2] * i[2]);
    i[0] = i[0] / L;
    i[1] = i[1] / L;
    i[2] = i[2] / L;
    
    const CBeamMaterial& material =
        static_cast<CBeamMaterial&>(*ElementMaterial_); // Pointer to material of the element
    double j[3];
    j[0] = material.n1;
    j[1] = material.n2;
    j[2] = material.n3;

    double k[3];
    k[0] = i[1]*j[2] - i[2]*j[1];
    k[1] = i[2]*j[0] - i[0]*j[2];
    k[2] = i[0]*j[1] - i[1]*j[0];

    // 1. 提取单元位移（通过 LocationMatrix）
    double d[12];
    for (unsigned int i = 0; i < ND_; i++)
    {
        if (LocationMatrix_[i])
            d[i] = Displacement[LocationMatrix_[i] - 1];
        else
            d[i] = 0.0;
    }

    double de[12] = {
        d[0]*i[0] + d[1]*i[1] + d[2]*i[2],
        d[0]*j[0] + d[1]*j[1] + d[2]*j[2],
        d[0]*k[0] + d[1]*k[1] + d[2]*k[2],
        d[3]*i[0] + d[4]*i[1] + d[5]*i[2],
        d[3]*j[0] + d[4]*j[1] + d[5]*j[2],
        d[3]*k[0] + d[4]*k[1] + d[5]*k[2],
        d[6]*i[0] + d[7]*i[1] + d[8]*i[2],
        d[6]*j[0] + d[7]*j[1] + d[8]*j[2],
        d[6]*k[0] + d[7]*k[1] + d[8]*k[2],
        d[9]*i[0] + d[10]*i[1] + d[11]*i[2],
        d[9]*j[0] + d[10]*j[1] + d[11]*j[2],
        d[9]*k[0] + d[10]*k[1] + d[11]*k[2]};
    
    // 5. 由局部位移算端部截面内力
    double E = material.E;
    double nu = material.nu;
    double A = material.Area;
    double Iy = material.Iy;
    double Iz = material.Iz;
    double Ip = material.Ip;
    
    double c1 = (A*E)/L;
    double c2 = (12.0*E*Iz)/(L * L * L);
    double c3 = (6.0*E*Iz)/(L * L);
    double c4 = (12.0*E*Iy)/(L * L * L);
    double c5 = (6.0*E*Iy)/(L * L);
    double c6 = (E*Ip)/(2.0*L*(nu + 1));
    double c7 = (4.0*E*Iy)/L;
    double c8 = (2.0*E*Iy)/L;
    double c9 = (4.0*E*Iz)/L;
    double c10 = (2.0*E*Iz)/L;

    stress[0] = c1*de[0] - c1*de[6];
    stress[1] = c2*de[1] + c3*de[5] - c2*de[7] + c3*de[11];
    stress[2] = c4*de[2] - c5*de[4] - c4*de[8] - c5*de[10];
    stress[3] = c6*de[3] - c6*de[9];
    stress[4] = c7*de[4] - c5*de[2] + c5*de[8] + c8*de[10];
    stress[5] = c3*de[1] - c3*de[7] + c9*de[5] + c10*de[11];
    stress[6] = c1*de[6] - c1*de[0];
    stress[7] = c2*de[7] - c3*de[5] - c2*de[1] - c3*de[11];
    stress[8] = c5*de[4] - c4*de[2] + c4*de[8] + c5*de[10];
    stress[9] = c6*de[9] - c6*de[3];
    stress[10] = c8*de[4] - c5*de[2] + c5*de[8] + c7*de[10];
    stress[11] = c3*de[1] - c3*de[7] + c10*de[5] + c9*de[11];
}

void CBeam::ElementStress(double *stress, double *Displacement, double *GaussPosition, double *GaussDisplacements, double *weights)
{
}

void CBeam::ElementTangentStiffness(double *Matrix)
{
}

void CBeam::ElementInternalForce(double *InternalForce, double *Displacement)
{
}

void CBeam::ElementPostInfo(double *stress, double *Displacement, double *PrePositions, double *PostPositions)
{
}

void CBeam::ElementCommitState()
{
}

