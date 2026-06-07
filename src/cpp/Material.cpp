/******************************
 * Author: gymcontento herry996341591@gmail.com
 * Date: 2026-05-18 11:48:00
 * LastEditors: gymcontento herry996341591@gmail.com
 * LastEditTime: 2026-06-02 15:34:14
 * FilePath: \STAPpp\src\cpp\Material.cpp
 * Description: 
 * 
 * Copyright (c) 2026 by ${git_name_email}, All Rights Reserved. 
 ******************************/
/*****************************************************************************/
/*  STAP++ : A C++ FEM code sharing the same input data file with STAP90     */
/*     Computational Dynamics Laboratory                                     */
/*     School of Aerospace Engineering, Tsinghua University                  */
/*                                                                           */
/*     Release 1.11, November 22, 2017                                       */
/*                                                                           */
/*     http://www.comdyn.cn/                                                 */
/*****************************************************************************/

#include "Material.h"

#include <iostream>
#include <fstream>
#include <iomanip>

using namespace std;

//	Read material data from stream Input
bool CBarMaterial::Read(ifstream& Input)
{
	Input >> nset;	// Number of property set

	Input >> E >> Area;	// Young's modulus and section area

	return true;
}

//	Write material data to Stream
void CBarMaterial::Write(COutputter& output)
{
	output << setw(16) << E << setw(16) << Area << endl;
}

bool CT3Material::Read(ifstream &Input)
{
	Input >> nset;	// Number of property set

	Input >> E >> poisson;	// Young's modulus and Poisson's ratio

	return true;
}

void CT3Material::Write(COutputter &output)
{
	output << setw(16) << E << setw(16) << poisson << endl;
}

bool CBeamMaterial::Read(ifstream &Input)
{
	Input >> nset;	// Number of property set

	Input >> E >> nu >> Area >> Ip >> Iz >> Iy >> n1 >> n2 >> n3;	// Young's modulus, Poisson's ratio, section area, second moment of area about local z-axis and y-axis

	return true;
}

void CBeamMaterial::Write(COutputter &output)
{
	output << setw(16) << E << setw(12) << nu << setw(12) << Area << setw(12) << Ip << setw(12) << Iy << setw(12) << Iz << endl;
}

bool CH8Material::Read(ifstream &Input)
{
	Input >> nset;	// Number of property set

	Input >> E >> nu;	// Young's modulus and Poisson's ratio

	return true;
}

void CH8Material::Write(COutputter &output)
{
	output << setw(16) << E << setw(12) << nu << endl;
}

bool CShellMaterial::Read(ifstream &Input)
{
    Input >> nset;	// Number of property set

	Input >> E >> nu >> h;	// Young's modulus and Poisson's ratio

	return true;
}

void CShellMaterial::Write(COutputter &output)
{
	output << setw(16) << E << setw(12) << nu << setw(12) << h << endl;
}

bool CPlateMaterial::Read(ifstream &Input)
{
    Input >> nset;	// Number of property set

	Input >> E >> nu >> h;	// Young's modulus and Poisson's ratio

	return true;
}

void CPlateMaterial::Write(COutputter &output)
{
	output << setw(16) << E << setw(12) << nu << setw(12) << h << endl;
}
