/*****************************************************************************/
/*  STAP++ : A C++ FEM code sharing the same input data file with STAP90     */
/*     Computational Dynamics Laboratory                                     */
/*     School of Aerospace Engineering, Tsinghua University                  */
/*                                                                           */
/*     Release 1.11, November 22, 2017                                       */
/*                                                                           */
/*     http://www.comdyn.cn/                                                 */
/*****************************************************************************/

#include "Domain.h"
#include "Bar.h"
#include "Outputter.h"
#include "OutputToVTK.h"
#include "Clock.h"

using namespace std;

int main(int argc, char *argv[])
{
	if (argc != 2) //  Print help message
	{
	    cout << "Usage: stap++ InputFileName\n";
		exit(1);
	}

	string filename(argv[1]);
    size_t found = filename.find_last_of('.');

    // If the input file name is provided with an extension
    if (found != std::string::npos) {
        if (filename.substr(found) == ".dat")
            filename = filename.substr(0, found);
        else {
            // The input file name must has an extension of 'dat'
            cout << "*** Error *** Invalid file extension: "
                 << filename.substr(found+1) << endl;
            exit(1);
        }
    }

    string InFile = filename + ".dat";
	string OutFile = filename + ".out";
    string OutVTK = filename + ".vtk";

	CDomain* FEMData = CDomain::GetInstance();

    Clock timer;
    timer.Start();

//  Read data and define the problem domain
	if (!FEMData->ReadData(InFile, OutFile))
	{
		cerr << "*** Error *** Data input failed!" << endl;
		exit(1);
	}

    double time_input = timer.ElapsedTime();

    COutputter* Output = COutputter::GetInstance();

#ifdef _POST_
    OutputToVTK* PostOutput = OutputToVTK::Instance(OutVTK);
#endif

    if (!FEMData->GetMODEX())
    {
        *Output << "Data check completed !" << endl << endl;
        return 0;
    }

//  Allocate global vectors and matrices, such as the Force, ColumnHeights,
//  DiagonalAddress and StiffnessMatrix, and calculate the column heights
//  and address of diagonal elements
	FEMData->AllocateMatrices();

// =====================================================================
//                    Solver Selection
// =====================================================================
#ifdef USE_NONLINEAR_SOLVER

    // =====================================================================
    //                   非线性弹塑性求解器 (Newton-Raphson)
    // =====================================================================

    double time_assemble = timer.ElapsedTime();

    unsigned int num_load_steps = FEMData->GetNSTEP();
    unsigned int max_iterations = 10000;
    double tolerance = 1e-6;

    for (unsigned int lcase = 0; lcase < FEMData->GetNLCASE(); lcase++)
    {
        for (unsigned int step = 1; step <= num_load_steps; step++)
        {
            FEMData->ClearIncrementalDisplacement();

            *Output << "===============================================" << endl;
            *Output << "   LOAD STEP " << step << " STARTING..." << endl;
            *Output << "===============================================" << endl;

            FEMData->ApplyIncrementalLoad(step, lcase + 1);

#ifdef _DEBUG_
            *Output << "--- Checkpoint: External and Residual Forces ---" << endl;
            for (unsigned int i = 0; i < FEMData->GetNEQ(); i++) {
                if (abs(FEMData->GetForceExt()[i]) > 1e-12) {
                    *Output << "  Eq No: " << setw(5) << i + 1
                            << " | ForceExt = " << setw(12) << FEMData->GetForceExt()[i]
                            << " | Residual = " << setw(12) << FEMData->GetResidualForce()[i] << endl;
                }
            }
            *Output << "===============================================\n" << endl;
#endif

            bool converged = false;

            for (unsigned int iter = 1; iter <= max_iterations; iter++)
            {
                FEMData->AssembleTangentStiffness();

                CLDLTSolver* Solver = new CLDLTSolver(FEMData->GetStiffnessMatrix());
                Solver->LDLT();
                Solver->BackSubstitution(FEMData->GetResidualForce());

                FEMData->UpdateDisplacements(FEMData->GetResidualForce());
                FEMData->CalculateInternalForce();

                double residual_norm = FEMData->CalculateResidualAndCheckNorm();

                *Output << "Iter " << iter << ": Residual Norm = " << residual_norm << endl;

                if (residual_norm < tolerance)
                {
                    converged = true;
                    delete Solver;
                    break;
                }

                delete Solver;
            }

            if (!converged) {
                cerr << "*** Error *** 非线性迭代在第 " << step << " 步不收敛！" << endl;
                exit(1);
            }

            FEMData->CommitState();

            *Output << "LOAD STEP " << step << " CONVERGED." << endl << endl;
            Output->OutputNodalDisplacement();
            Output->OutputElementStress();

#ifdef _POST_
            PostOutput->OutputStepVTK(step);
#endif
        }
    }

#else   // USE_NONLINEAR_SOLVER

    // =====================================================================
    //                   线性弹性求解器 (Linear Elastic)
    // =====================================================================

    // 1. 组装弹性刚度矩阵 (仅一次)
    FEMData->AssembleStiffnessMatrix();

    double time_assemble = timer.ElapsedTime();

    // 2. LDL^T 分解
    CLDLTSolver* Solver = new CLDLTSolver(FEMData->GetStiffnessMatrix());
    Solver->LDLT();

    // 3. 逐个载荷工况求解
    for (unsigned int lcase = 0; lcase < FEMData->GetNLCASE(); lcase++)
    {
        FEMData->AssembleForce(lcase + 1);
        Solver->BackSubstitution(FEMData->GetForce());

        *Output << " LOAD CASE" << setw(5) << lcase + 1 << endl << endl << endl;

#ifdef _DEBUG_
        Output->PrintDisplacement();
#endif

        Output->OutputNodalDisplacement();
        Output->OutputElementStress();

#ifdef _POST_
        PostOutput->OutputElementStress();
#endif
    }

    delete Solver;

#endif  // USE_NONLINEAR_SOLVER

    double time_solution = timer.ElapsedTime();

    timer.Stop();

    *Output << "\n S O L U T I O N   T I M E   L O G   I N   S E C \n\n"
            << "     TIME FOR INPUT PHASE = " << time_input << endl
            << "     TIME FOR CALCULATION OF STIFFNESS MATRIX = " << time_assemble - time_input << endl
            << "     TIME FOR FACTORIZATION AND LOAD CASE SOLUTIONS = " << time_solution - time_assemble << endl << endl
            << "     T O T A L   S O L U T I O N   T I M E = " << time_solution << endl << endl;

	return 0;
}
