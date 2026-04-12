#include "T3.h"

#include <iostream>
#include <iomanip>
#include <cmath>

using namespace std;

CT3::CT3()
{
    NEN_ = 3;
    nodes_ = new CNode*[NEN_];

    ND_ = 9;	
    LocationMatrix_ = new unsigned int[ND_];
    ElementMaterial_ = nullptr;
}

CT3::~CT3()
{
    delete[] nodes_;
    delete[] LocationMatrix_;
}

bool CT3::Read(ifstream &Input, CMaterial *MaterialSets, CNode *NodeList)
{
    unsigned int MSet;	// Material property set number
    unsigned int N1, N2, N3;	// Node numbers of the element nodes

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
		   << setw(9) << nodes_[1]->NodeNumber 
           << setw(9) << nodes_[2]->NodeNumber 
           << setw(12) << ElementMaterial_->nset << endl;
}

void CT3::ElementStiffness(double *Matrix)
{
}

void CT3::ElementStress(double *stress, double *Displacement)
{
}
