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

#include <cmath>
#include "Node.h"
#include "Material.h"

using namespace std;

//! Material state at each Gauss integration point (history + trial for nonlinear analysis)
struct MaterialState {
    double stress_converged[6] = {0.0};  // converged stress (max 6 components: 3D)
    double alpha_converged = 0.0;         // accumulated等效塑性应变

    double stress_trial[6] = {0.0};       // trial stress in current iteration
    double alpha_trial = 0.0;

    double strain_converged[6] = {0.0};   // converged total strain (for incremental formulation)
    double strain_trial[6] = {0.0};       // current iteration total strain

    // --- Consistent tangent storage (written by ReturnMapping, read by GetTangentStiffness) ---
    double s_trial_dev[6] = {0.0};        // deviatoric trial stress (for unit flow direction n)
    double q_trial = 0.0;                 // von Mises equivalent trial stress
    double delta_gamma = 0.0;             // plastic multiplier increment
};

template <class type> void clear( type* a, unsigned int N );	// Clear an array

inline void normalize(double ptr[3])
{
    double len = sqrt(ptr[0]*ptr[0] + ptr[1]*ptr[1] + ptr[2]*ptr[2]);
    if (len > 0)
    {
        ptr[0] /= len;
        ptr[1] /= len;
        ptr[2] /= len;
    }
}

//!	Element base class
/*!	All type of element classes should be derived from this base class */
class CElement
{
protected:

//!	Number of nodes per element
	unsigned int NEN_;

//!	Nodes of the element
	CNode** nodes_;

//!	Material of the element
	CMaterial* ElementMaterial_;	//!< Pointer to an element of MaterialSetList[][]
    
//! Location Matrix of the element
    unsigned int* LocationMatrix_;

//! Dimension of the location matrix
    unsigned int ND_;

public:

//!	Constructor
	CElement() : NEN_(0), nodes_(nullptr), ElementMaterial_(nullptr) {}

//! Virtual deconstructor
    virtual ~CElement() {
        if (nodes_)
            delete [] nodes_;
        
        if (ElementMaterial_)
            delete [] ElementMaterial_;
        
        if (LocationMatrix_)
            delete [] LocationMatrix_;
    }

//!	Read element data from stream Input
	virtual bool Read(ifstream& Input, CMaterial* MaterialSets, CNode* NodeList) = 0;

//!	Write element data to stream
	virtual void Write(COutputter& output) = 0;

//! Generate location matrix: the global equation number that corresponding to each DOF of the element
//	Caution:  Equation number is numbered from 1 !
    virtual void GenerateLocationMatrix() = 0;

//! Return the size of the element stiffness matrix (stored as an array column by column)
    virtual unsigned int SizeOfStiffnessMatrix()
    {
        unsigned int size = 0;
        for (unsigned int i = 1; i <= ND_; i++)
            size += i;
        
        return size;
    }

//!	Calculate element stiffness matrix (Upper triangular matrix, stored as an array column by colum)
	virtual void ElementStiffness(double* stiffness) = 0; 

//!	Calculate element stress 
	virtual void ElementStress(double* stress, double* Displacement) = 0;

//! Calculate the tangent stiffness matrix (for nonlinear analysis, default to elastic stiffness)
    virtual void ElementTangentStiffness(double* Matrix) = 0;

//! Calculate the internal force vector of the element based on the current total nodal displacements (for nonlinear analysis, default to elastic internal force)
    virtual void ElementInternalForce(double* InternalForce, double* Displacement) = 0;

//! Commit the current step's solution as the converged solution for the next step
    virtual void ElementCommitState() = 0;

//! Return number of nodes per element
    inline unsigned int GetNEN() { return NEN_; }
    
//!	Return nodes of the element
	inline CNode** GetNodes() { return nodes_; }

//!	Return material of the element
	inline CMaterial* GetElementMaterial() { return ElementMaterial_; }
    
    //! Return the Location Matrix of the element
    inline unsigned int* GetLocationMatrix() { return LocationMatrix_; }
    
    //! Return the dimension of the location matrix
    inline unsigned int GetND() { return ND_; }
};
