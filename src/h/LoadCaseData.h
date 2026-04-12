/*****************************************************************************/
/*  STAP++ : A C++ FEM code sharing the same input data file with STAP90     */
/*     Computational Dynamics Laboratory                                     */
/*     School of Aerospace Engineering, Tsinghua University                  */
/*                                                                           */
/*     Release 1.11, November 22, 2017                                       */
/*                                                                           */
/*     http://www.comdyn.cn/                                                 */
/*****************************************************************************/

#pragma once

#include "Outputter.h"

using namespace std;

//! Class LoadData is used to store load data
class CLoadCaseData
{
public:

	unsigned int nloads;	//!< Number of concentrated loads in this load case
	unsigned int* node;		//!< Node number to which this load is applied
	unsigned int* dof;		//!< Degree of freedom number for this load component
	double* load;			//!< Magnitude of load

	// distributed load
	unsigned int unloads;  // 均布荷载数量
    unsigned int* unitnode_1;    // 节点1编号
    unsigned int* unitnode_2;        // 节点2编号
    double* uload;        // 均布荷载值
    double* direction_x;          
	double* direction_y;
	double* direction_z;
	
public:

	CLoadCaseData() : nloads(0), node(NULL), dof(NULL), load(NULL) {};
	~CLoadCaseData();

//!	Set nloads, and new array node, dof and load
	void Allocate(unsigned int num);

	// Allocate distributed load data
	void AllocateDistributedLoad(unsigned int num);

//!	Read load case data from stream Input
	bool Read(ifstream& Input);

//!	Write concentrated load case data to stream
	void Write(COutputter& output);
//!	Write distributed load case data to stream
	void WriteDistributedLoad(COutputter& output);
};
