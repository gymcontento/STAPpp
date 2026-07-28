/******************************
 * Author: gymcontento herry996341591@gmail.com
 * Date: 2026-05-18 11:59:33
 * LastEditors: gymcontento herry996341591@gmail.com
 * LastEditTime: 2026-06-08 11:08:12
 * FilePath: \STAPpp\src\cpp\T3.cpp
 * Description: 
 * 
 * Copyright (c) 2026 by ${git_name_email}, All Rights Reserved. 
 ******************************/
#include "T3.h"

CT3::CT3()
{
    NEN_ = 3;	// Each element has 3 nodes
    nodes_ = new CNode*[NEN_];
    
    ND_ = 9;
    LocationMatrix_ = new unsigned int[ND_];

    ElementMaterial_ = nullptr;

	for (int p = 0; p < 3; p++) {
		for (int i = 0; i < 3; i++) {
			m_States[p].stress_converged[i] = 0.0;
			m_States[p].stress_trial[i] = 0.0;
		}
		m_States[p].alpha_converged = 0.0;
		m_States[p].alpha_trial = 0.0;
	}
}

CT3::~CT3()
{
}

inline double dot(const double* p1, const double* p2)
{
	return p1[0]*p2[0] + p1[1]*p2[1] + p1[2]*p2[2];
}

bool CT3::Read(ifstream &Input, CMaterial *MaterialSets, CNode *NodeList)
{
	unsigned int MSet;	// Material property set number
	unsigned int N1, N2, N3;	// Node numbers

	Input >> N1 >> N2 >> N3 >> MSet;
    ElementMaterial_ = dynamic_cast<CT3Material*>(MaterialSets) + MSet - 1;
	nodes_[0] = &NodeList[N1 - 1];
	nodes_[1] = &NodeList[N2 - 1];
	nodes_[2] = &NodeList[N3 - 1];

	return true;
}

void CT3::Write(COutputter &output)
{
	output << setw(11) << nodes_[0]->NodeNumber
		<< setw(9) << nodes_[1]->NodeNumber << setw(9) << nodes_[2]->NodeNumber 
		<< setw(12) << ElementMaterial_->nset << endl;
}

void Convert2dTo3dT3(const double* ke, double* Matrix, const double i[3], const double j[3])
{
	// Implementation for converting 2D stiffness matrix to 3D
	Matrix[0] = i[0]*i[0]*ke[0] + j[0]*j[0]*ke[1] + 2*i[0]*j[0]*ke[2];
	Matrix[1] = i[1]*i[1]*ke[0] + j[1]*j[1]*ke[1] + 2*i[1]*j[1]*ke[2];
	Matrix[2] = i[1]*(i[0]*ke[0] + j[0]*ke[2]) + j[1]*(i[0]*ke[2] + j[0]*ke[1]);
	Matrix[3] = i[2]*i[2]*ke[0] + j[2]*j[2]*ke[1] + 2*i[2]*j[2]*ke[2];
	Matrix[4] = i[2]*(i[1]*ke[0] + j[1]*ke[2]) + j[2]*(i[1]*ke[2] + j[1]*ke[1]);
	Matrix[5] = i[2]*(i[0]*ke[0] + j[0]*ke[2]) + j[2]*(i[0]*ke[2] + j[0]*ke[1]);
	Matrix[6] = i[0]*i[0]*ke[3] + j[0]*j[0]*ke[6] + 2*i[0]*j[0]*ke[7];
	Matrix[7] = i[0]*(i[2]*ke[5] + j[2]*ke[4]) + j[0]*(i[2]*ke[9] + j[2]*ke[8]);
	Matrix[8] = i[0]*(i[1]*ke[5] + j[1]*ke[4]) + j[0]*(i[1]*ke[9] + j[1]*ke[8]);
	Matrix[9] = i[0]*(i[0]*ke[5] + j[0]*ke[4]) + j[0]*(i[0]*ke[9] + j[0]*ke[8]);
	Matrix[10] = i[1]*i[1]*ke[3] + j[1]*j[1]*ke[6] + 2*i[1]*j[1]*ke[7];
	Matrix[11] = i[1]*(i[0]*ke[3] + j[0]*ke[7]) + j[1]*(i[0]*ke[7] + j[0]*ke[6]);
	Matrix[12] = i[1]*(i[2]*ke[5] + j[2]*ke[4]) + j[1]*(i[2]*ke[9] + j[2]*ke[8]);
	Matrix[13] = i[1]*(i[1]*ke[5] + j[1]*ke[4]) + j[1]*(i[1]*ke[9] + j[1]*ke[8]);
	Matrix[14] = i[1]*(i[0]*ke[5] + j[0]*ke[4]) + j[1]*(i[0]*ke[9] + j[0]*ke[8]);
	Matrix[15] = i[2]*i[2]*ke[3] + j[2]*j[2]*ke[6] + 2*i[2]*j[2]*ke[7];
	Matrix[16] = i[2]*(i[1]*ke[3] + j[1]*ke[7]) + j[2]*(i[1]*ke[7] + j[1]*ke[6]);
	Matrix[17] = i[2]*(i[0]*ke[3] + j[0]*ke[7]) + j[2]*(i[0]*ke[7] + j[0]*ke[6]);
	Matrix[18] = i[2]*(i[2]*ke[5] + j[2]*ke[4]) + j[2]*(i[2]*ke[9] + j[2]*ke[8]);
	Matrix[19] = i[2]*(i[1]*ke[5] + j[1]*ke[4]) + j[2]*(i[1]*ke[9] + j[1]*ke[8]);
	Matrix[20] = i[2]*(i[0]*ke[5] + j[0]*ke[4]) + j[2]*(i[0]*ke[9] + j[0]*ke[8]);
	Matrix[21] = i[0]*i[0]*ke[10] + j[0]*j[0]*ke[15] + 2*i[0]*j[0]*ke[16];
	Matrix[22] = i[0]*(i[2]*ke[12] + j[2]*ke[11]) + j[0]*(i[2]*ke[18] + j[2]*ke[17]);
	Matrix[23] = i[0]*(i[1]*ke[12] + j[1]*ke[11]) + j[0]*(i[1]*ke[18] + j[1]*ke[17]);
	Matrix[24] = i[0]*(i[0]*ke[12] + j[0]*ke[11]) + j[0]*(i[0]*ke[18] + j[0]*ke[17]);
	Matrix[25] = i[0]*(i[2]*ke[14] + j[2]*ke[13]) + j[0]*(i[2]*ke[20] + j[2]*ke[19]);
	Matrix[26] = i[0]*(i[1]*ke[14] + j[1]*ke[13]) + j[0]*(i[1]*ke[20] + j[1]*ke[19]);
	Matrix[27] = i[0]*(i[0]*ke[14] + j[0]*ke[13]) + j[0]*(i[0]*ke[20] + j[0]*ke[19]);
	Matrix[28] = i[1]*i[1]*ke[10] + j[1]*j[1]*ke[15] + 2*i[1]*j[1]*ke[16];
	Matrix[29] = i[1]*(i[0]*ke[10] + j[0]*ke[16]) + j[1]*(i[0]*ke[16] + j[0]*ke[15]);
	Matrix[30] = i[1]*(i[2]*ke[12] + j[2]*ke[11]) + j[1]*(i[2]*ke[18] + j[2]*ke[17]);
	Matrix[31] = i[1]*(i[1]*ke[12] + j[1]*ke[11]) + j[1]*(i[1]*ke[18] + j[1]*ke[17]);
	Matrix[32] = i[1]*(i[0]*ke[12] + j[0]*ke[11]) + j[1]*(i[0]*ke[18] + j[0]*ke[17]);
	Matrix[33] = i[1]*(i[2]*ke[14] + j[2]*ke[13]) + j[1]*(i[2]*ke[20] + j[2]*ke[19]);
	Matrix[34] = i[1]*(i[1]*ke[14] + j[1]*ke[13]) + j[1]*(i[1]*ke[20] + j[1]*ke[19]);
	Matrix[35] = i[1]*(i[0]*ke[14] + j[0]*ke[13]) + j[1]*(i[0]*ke[20] + j[0]*ke[19]);
	Matrix[36] = i[2]*i[2]*ke[10] + j[2]*j[2]*ke[15] + 2*i[2]*j[2]*ke[16];
	Matrix[37] = i[2]*(i[1]*ke[10] + j[1]*ke[16]) + j[2]*(i[1]*ke[16] + j[1]*ke[15]);
	Matrix[38] = i[2]*(i[0]*ke[10] + j[0]*ke[16]) + j[2]*(i[0]*ke[16] + j[0]*ke[15]);
	Matrix[39] = i[2]*(i[2]*ke[12] + j[2]*ke[11]) + j[2]*(i[2]*ke[18] + j[2]*ke[17]);
	Matrix[40] = i[2]*(i[1]*ke[12] + j[1]*ke[11]) + j[2]*(i[1]*ke[18] + j[1]*ke[17]);
	Matrix[41] = i[2]*(i[0]*ke[12] + j[0]*ke[11]) + j[2]*(i[0]*ke[18] + j[0]*ke[17]);
	Matrix[42] = i[2]*(i[2]*ke[14] + j[2]*ke[13]) + j[2]*(i[2]*ke[20] + j[2]*ke[19]);
	Matrix[43] = i[2]*(i[1]*ke[14] + j[1]*ke[13]) + j[2]*(i[1]*ke[20] + j[1]*ke[19]);
	Matrix[44] = i[2]*(i[0]*ke[14] + j[0]*ke[13]) + j[2]*(i[0]*ke[20] + j[0]*ke[19]);
}

void CT3::GenerateLocationMatrix()
{
	unsigned int i = 0;
	for (unsigned int N = 0; N < NEN_; N++)
		for (unsigned int D = 0; D < 3; D++)
			LocationMatrix_[i++] = nodes_[N]->bcode[D];
}

void CT3::ElementStiffness(double *Matrix)
{
	clear(Matrix, SizeOfStiffnessMatrix());

//	nodes of the element
	const CNode& n1 = *nodes_[0];
	const CNode& n2 = *nodes_[1];
	const CNode& n3 = *nodes_[2];

//  Calculate the element edge vectors
	double p31[3] = {n3.XYZ[0] - n1.XYZ[0], n3.XYZ[1] - n1.XYZ[1], n3.XYZ[2] - n1.XYZ[2]};
	double p21[3] = {n2.XYZ[0] - n1.XYZ[0], n2.XYZ[1] - n1.XYZ[1], n2.XYZ[2] - n1.XYZ[2]};
	double p32[3] = {n3.XYZ[0] - n2.XYZ[0], n3.XYZ[1] - n2.XYZ[1], n3.XYZ[2] - n2.XYZ[2]};

//  Calculate normal vector and the area of the element
	double nv[3] = {p31[1]*p21[2] - p31[2]*p21[1], p31[2]*p21[0] - p31[0]*p21[2], p31[0]*p21[1] - p31[1]*p21[0]};
	double Area = 0.5*sqrt(nv[0]*nv[0] + nv[1]*nv[1] + nv[2]*nv[2]);
	normalize(nv);

// 	Establish a local coordinate
	double i[3] = {p21[0], p21[1], p21[2]};
	normalize(i);
	double j[3] = {i[1]*nv[2] - i[2]*nv[1], i[2]*nv[0] - i[0]*nv[2], i[0]*nv[1] - i[1]*nv[0]};

//  Calculate the element stiffness matrix
//  The strain in T3 is constant and can be expressed by the nodal displacements
//  Expressing the strains in local coordinate
	double x32 = dot(p32, i);
	double y23 = -dot(p32, j);    
	double x13 = -dot(p31, i);
	double y31 = dot(p31, j);
	double x21 = dot(p21, i);
	double y12 = 0.0;

    CT3Material& material =
        *static_cast<CT3Material*>(ElementMaterial_); // Pointer to material of the element
	double E = material.E;
	double nu = material.poisson;

	double ke[21];
	double coef = E / (4 * Area * (1 - nu * nu));
	double va = (1 - nu) * 0.5;

	// Only display upper triangular part of the stiffness matrix, which is stored as an array column by column
	// The sequence of elements is from left to right and from diagonal to top 
	ke[0] = coef * (va*(x32*x32)+y23*y23);
	ke[1] = coef * (va*(y23*y23)+x32*x32);
	ke[2] = coef * (x32*y23*((1+nu)*0.5));
	ke[3] = coef * (va*(x13*x13)+y31*y31);
	ke[4] = coef * (nu*x32*y31+va*x13*y23);
	ke[5] = coef * (y23*y31+va*x13*x32);
	ke[6] = coef * (va*(y31*y31)+x13*x13);
	ke[7] = coef * (x13*y31*((1+nu)*0.5));
	ke[8] = coef * (x13*x32+va*y23*y31);
	ke[9] = coef * (nu*x13*y23+va*x32*y31);
	ke[10] = coef * (va*(x21*x21)+y12*y12);
	ke[11] = coef * (nu*x13*y12+va*x21*y31);
	ke[12] = coef * (y12*y31+va*x13*x21);
	ke[13] = coef * (nu*x32*y12+va*x21*y23);
	ke[14] = coef * (y12*y23+va*x21*x32);
	ke[15] = coef * (va*(y12*y12)+x21*x21);
	ke[16] = coef * (x21*y12*((1+nu)*0.5));
	ke[17] = coef * (x13*x21+va*y12*y31);
	ke[18] = coef * (nu*x21*y31+va*x13*y12);
	ke[19] = coef * (x21*x32+va*y12*y23);
	ke[20] = coef * (nu*x21*y23+va*x32*y12);

	// Convert ke from 2d to 3d
	Convert2dTo3dT3(ke, Matrix, i, j); 
}

void CT3::ElementStress(double *stress, double *Displacement, double GaussPosition[9],
                              double GaussDisplacements[9], double weights[3])
{
	//	nodes of the element
	const CNode& n1 = *nodes_[0];
	const CNode& n2 = *nodes_[1];
	const CNode& n3 = *nodes_[2];

//  Calculate the element edge vectors
	double p31[3] = {n3.XYZ[0] - n1.XYZ[0], n3.XYZ[1] - n1.XYZ[1], n3.XYZ[2] - n1.XYZ[2]};
	double p21[3] = {n2.XYZ[0] - n1.XYZ[0], n2.XYZ[1] - n1.XYZ[1], n2.XYZ[2] - n1.XYZ[2]};
	double p32[3] = {n3.XYZ[0] - n2.XYZ[0], n3.XYZ[1] - n2.XYZ[1], n3.XYZ[2] - n2.XYZ[2]};

//  Calculate normal vector and the area of the element
	double nv[3] = {p31[1]*p21[2] - p31[2]*p21[1], p31[2]*p21[0] - p31[0]*p21[2], p31[0]*p21[1] - p31[1]*p21[0]};
	double Area = 0.5*sqrt(nv[0]*nv[0] + nv[1]*nv[1] + nv[2]*nv[2]);
	normalize(nv);

// 	Establish a local coordinate
	double i[3] = {p21[0], p21[1], p21[2]};
	normalize(i);
	double j[3] = {i[1]*nv[2] - i[2]*nv[1], i[2]*nv[0] - i[0]*nv[2], i[0]*nv[1] - i[1]*nv[0]};

//  Calculate the element stiffness matrix
//  The strain in T3 is constant and can be expressed by the nodal displacements
//  Expressing the strains in local coordinate
	double x32 = dot(p32, i);
	double y23 = -dot(p32, j);    
	double x13 = -dot(p31, i);
	double y31 = dot(p31, j);
	double x21 = dot(p21, i);
	double y12 = 0.0;

	// form d first.
    // d represent 3d displacements at boundary nodes.
    double d[9];
    for (unsigned index = 0; index < 9; ++index)
    {
        if (LocationMatrix_[index])
            d[index] = Displacement[LocationMatrix_[index] - 1];
        else
            d[index] = 0;
    }

	double de[6] = {
		d[0]*i[0] + d[1]*i[1] + d[2]*i[2],
		d[0]*j[0] + d[1]*j[1] + d[2]*j[2],
		d[3]*i[0] + d[4]*i[1] + d[5]*i[2],
		d[3]*j[0] + d[4]*j[1] + d[5]*j[2],
		d[6]*i[0] + d[7]*i[1] + d[8]*i[2],
		d[6]*j[0] + d[7]*j[1] + d[8]*j[2],};
	
	CT3Material& material = *static_cast<CT3Material*>(ElementMaterial_);

	double E = material.E;
	double nu = material.poisson;
	double coef = E / (2*Area*(1 - nu*nu));

	stress[0] = coef * (de[4]*y12 - de[0]*(y12 + y31) + de[2]*y31 - de[1]*(nu*x13 + nu*x21) + de[3]*nu*x13 + de[5]*nu*x21);
	stress[1] = coef * (de[3]*x13 - de[1]*(x13 + x21) + de[5]*x21 - de[0]*(nu*y12 + nu*y31) + de[4]*nu*y12 + de[2]*nu*y31);
	stress[2] = coef * ((nu - 1)*(de[0]*x13 - de[2]*x13 + de[0]*x21 - de[4]*x21 + de[1]*y12 - de[5]*y12 + de[1]*y31 - de[3]*y31))*0.5;

#ifdef _TEST_
    for (unsigned index = 0; index < 3; index++)
    {
        weights[index] = Area / 3;
    }
    for (unsigned GPindex = 0; GPindex < 3; ++GPindex)
    {
        for (unsigned dof = 0; dof < 3; dof++)
        {
            unsigned index = GPindex * 3 + dof;
            GaussPosition[index] = nodes_[GPindex]->XYZ[dof] * 2. / 3. +
                                   nodes_[(GPindex + 1) % 3]->XYZ[dof] / 6. +
                                   nodes_[(GPindex + 2) % 3]->XYZ[dof] / 6.;
            GaussDisplacements[index] =
                d[index] * 2. / 3. + d[(index + 3) % 9] / 6. + d[(index + 6) % 9] / 6.;
        }
    }
#endif
}

// Forwarding override to match base class signature
void CT3::ElementStress(double *stress, double *Displacement)
{
	// Call the extended implementation without Gauss outputs
	CT3::ElementStress(stress, Displacement, nullptr, nullptr, nullptr);
}


void CT3::ElementTangentStiffness(double *Matrix)
{
}

void CT3::ElementInternalForce(double *InternalForce, double *Displacement)
{
}

void CT3::ElementPostInfo(double *stress, double *Displacement, double *PrePositions, double *PostPositions)
{
	ElementStress(stress, Displacement, nullptr, nullptr, nullptr);
    for (unsigned index = 0; index < 9; ++index)
    {
        if (LocationMatrix_[index])  
        {
            PrePositions[index] = nodes_[index / 3]->XYZ[index % 3];
            PostPositions[index] = PrePositions[index] + Displacement[LocationMatrix_[index] - 1];
        }
        else
        {
            PrePositions[index] = PostPositions[index] = nodes_[index / 3]->XYZ[index % 3];
        }
    }
}

void CT3::ElementCommitState()
{
}
