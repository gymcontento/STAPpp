/*****************************************************************************/
/*  STAP++ : A C++ FEM code sharing the same input data file with STAP90     */
/*     Computational Dynamics Laboratory                                     */
/*     School of Aerospace Engineering, Tsinghua University                  */
/*                                                                           */
/*     Release 1.11, November 22, 2017                                       */
/*                                                                           */
/*     http://www.comdyn.cn/                                                 */
/*****************************************************************************/

#include "LoadCaseData.h"

#include <iomanip>
#include <iostream>

using namespace std;

CLoadCaseData :: ~CLoadCaseData()
{
	delete [] node;
	delete [] dof;
	delete [] load;
}

void CLoadCaseData :: Allocate(unsigned int num)
{
	nloads = num;
	node = new unsigned int[nloads];
	dof = new unsigned int[nloads];
	load = new double[nloads];
}
void CLoadCaseData::AllocateDistributedLoad(unsigned int num) {
	unloads = num;
	if (unloads == 0) return;
		
	unitnode_1 = new unsigned int[unloads];
	unitnode_2 = new unsigned int[unloads];
	uload = new double[unloads];
	direction_x = new double[unloads];
	direction_y = new double[unloads];
	direction_z = new double[unloads];
};

//	Read load case data from stream Input
//  荷载类型：均布、集中
//  荷载作用位置：均布来说（两点连线），集中荷载来说是个点
//  荷载的方向：单位向量
//  荷载的大小
bool CLoadCaseData :: Read(ifstream& Input)
{
//	Load case number (LL) and number of concentrated loads in this load case(NL)
	//NL is the number of concentrated loads in this load case
	unsigned int NL;

	Input >> NL;

	Allocate(NL);

	for (unsigned int i = 0; i < NL; i++)
		Input >> node[i] >> dof[i] >> load[i];

	// 读取均布荷载数量
    unsigned int NUL;
    Input >> NUL;
	AllocateDistributedLoad(NUL);

	for (unsigned int i = 0; i < NUL; i++)
		Input >> unitnode_1[i] >> unitnode_2[i] >> uload[i]
			>> direction_x[i] >> direction_y[i] >> direction_z[i];

	return true;
}

//	Write concentrated load case data to stream
void CLoadCaseData::Write(COutputter& output)
{
	for (unsigned int i = 0; i < nloads; i++)
		output << setw(7) << node[i] << setw(13) << dof[i]  << setw(19) << load[i] << endl;
}

//	Write distributed load case data to stream
void CLoadCaseData::WriteDistributedLoad(COutputter& output)
{
	for (unsigned int i = 0; i < unloads; i++)
	{
		// calculate the direction vector
		double norm = sqrt(direction_x[i] * direction_x[i] + direction_y[i] * direction_y[i] + direction_z[i] * direction_z[i]);
		if (norm == 0) continue;
		direction_x[i] /= norm;
		direction_y[i] /= norm;
		direction_z[i] /= norm;

		output << setw(7) << unitnode_1[i] 
			<< setw(13) << unitnode_2[i] 
			<< setw(19) << direction_x[i] 
			<< setw(17) << direction_y[i] 
			<< setw(17) << direction_z[i] 
			<< setw(15) << uload[i] << endl;
	}	
}
