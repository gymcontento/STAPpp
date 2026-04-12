#ifndef T3_H
#define T3_H

#include "Element.h"

using namespace std;
//伪代码
//T3单元类
//
class CT3 : public CElement
{
public:
    CT3();
    ~CT3();

//!	Read element data from stream Input
	virtual bool Read(ifstream& Input, CMaterial* MaterialSets, CNode* NodeList);

//!	Write element data to stream
	virtual void Write(COutputter& output);

//!	Calculate element stiffness matrix
	virtual void ElementStiffness(double* Matrix);

//!	Calculate element stress
	virtual void ElementStress(double* stress, double* Displacement);
};


#endif