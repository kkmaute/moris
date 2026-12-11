/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_Trust_Region_Optimizer.cpp
 *
 */

#include "cl_Communication_Tools.hpp"
//------------------------------------------------------------------------------
// nla includes
#include "cl_NLA_Trust_Region_Solver.hpp"
#include "cl_NLA_Convergence.hpp"
#include "cl_NLA_Nonlinear_Solver.hpp"
#include "cl_NLA_Solver_Nonconformal_Remapping.hpp"
#include "cl_NLA_Solver_Load_Control.hpp"
//------------------------------------------------------------------------------
// dla includes
#include "cl_SOL_Matrix_Vector_Factory.hpp"
#include "cl_DLA_Linear_Solver_Algorithm.hpp"
#include "cl_DLA_Solver_Interface.hpp"
#include "cl_SOL_Enums.hpp"
#include "cl_SOL_Dist_Matrix.hpp"
#include "cl_SOL_Dist_Vector.hpp"
#include "cl_DLA_Linear_Solver.hpp"
#include "cl_DLA_Linear_Problem.hpp"
//------------------------------------------------------------------------------
// linalg includes
#include "cl_Matrix.hpp"
#include "fn_linspace.hpp"
#include "fn_trans.hpp"
#include "fn_norm.hpp"
//------------------------------------------------------------------------------
// std includes
#include <ctime>
#include <cmath>
#include <tuple>
//------------------------------------------------------------------------------
// logging includes
#include "cl_Logger.hpp"
#include "cl_Tracer.hpp"
#include "HDF5_Tools.hpp"
//------------------------------------------------------------------------------
using namespace moris;
using namespace NLA;
using namespace dla;

//--------------------------------------------------------------------------------------------------------------------------

Trust_Region_Solver::Trust_Region_Solver( const Parameter_List& aParameterlist )
        : Nonlinear_Algorithm( aParameterlist )
{

}
//--------------------------------------------------------------------------------------------------------------------------
// Trust_Region_Solver::Trust_Region_Solver(  )
//         : Nonlinear_Algorithm()
// {
//     mLinSolverManager = new dla::Linear_Solver();
    
  
// }

//--------------------------------------------------------------------------------------------------------------------------

Trust_Region_Solver::Trust_Region_Solver( dla::Linear_Solver * aLinSolver )
        : Nonlinear_Algorithm()
{
    mLinSolverManager = aLinSolver;
    
}

//--------------------------------------------------------------------------------------------------------------------------

Trust_Region_Solver::~Trust_Region_Solver()
{
    if ( mLinSolverOwned )
    {
        delete mLinSolverManager;
    }
}

//--------------------------------------------------------------------------------------------------------------------------
void Trust_Region_Solver::solver_nonlinear_system( Nonlinear_Problem *aNonlinearProblem )
{
    Tracer tTracer( "NonLinearAlgorithm", "Trust Region Solver", "Solve" );

    // Define flag to exit out of trust region solver loop
    bool tConverged = false;
    
    sol::Matrix_Vector_Factory tMatFactory( sol::MapType::Petsc );

    std::string tStepType;

    // set nonlinear system
    mNonlinearProblem = aNonlinearProblem;

    // Set loadControlStrategy
    Solver_Load_Control tLoadControlStrategy( mParameterListNonlinearSolver );

    // remapping strategy
    Solver_Nonconformal_Remapping tRemappingStrategy( mParameterListNonlinearSolver );

    // initialize load control parameter
    real tLoadFactor = tLoadControlStrategy.get_initial_load_factor();

    gLogger.set_action_data(
            "NonLinearAlgorithm",
            "Trust Region Solver",
            "Solve",
            "LoadFactor",
            tLoadFactor );

    // Zero out the initial guess
    //mNonlinearProblem->get_full_vector()->vec_put_scalar( 0.0 );

    // Set trust region flag to true for solver interface
    mNonlinearProblem->get_solver_interface()->set_trust_region_flag( true );

    // Set IQI (objective functional for the trust region solver to minimize)
    Vector< std::string > tIQIs = mParameterListNonlinearSolver.get< Vector< std::string > >( "NLA_trust_region_objective" );
    mNonlinearProblem->get_solver_interface()->set_trust_region_IQI_name( tIQIs );

    //const char* tFileName = "Initial_Sol_Vec.hdf5";
    //tInitGuess->read_vector_from_HDF5(tFileName, "Res_Vec");
    //tInitGuess->vector_global_assembly();
    if ( mNonlinearProblem->get_solver_interface()->is_unit_test() )
    {
         //declare IDs and vec
        Matrix< DDSMat > tIDs(3,1,0);
        Matrix< DDRMat > tVals(3,1,0.0);
        tIDs( 1, 0 ) = 1;
        tIDs( 2, 0 ) = 2;

        tVals( 0, 0 ) = (0.0);
        tVals( 1, 0 ) = (0.0);
        tVals( 2, 0 ) = (0.0);
        mNonlinearProblem->get_full_vector()->sum_into_global_values( tIDs, tVals );
        mNonlinearProblem->get_full_vector()->vector_global_assembly();

    }
   
    Matrix< DDRMat > tUpdateOld;

    // Get trust region size
    real tTrSize = mParameterListNonlinearSolver.get< real >( "NLA_trust_region_size" );

    // get maximum number of iterations
    sint tMaxIts = mParameterListNonlinearSolver.get< sint >( "NLA_max_iter" );

    // increase maximum number of iterations by one if static residual is required
    if ( mMyNonLinSolverManager->get_compute_static_residual_flag() )
    {
        tMaxIts++;
    }

    //Compute initial obj val
    mNonlinearProblem->get_solver_interface()->compute_IQI();
    Vector< Matrix< DDRMat > > tInitIQIVal = mNonlinearProblem->get_solver_interface()->get_IQI();
   

    // get iteration id when references norm are computed
    sint tRefIts = mParameterListNonlinearSolver.get< sint >( "NLA_ref_iter" );

    // get option for computing residual and jacobian: separate or together
    bool tCombinedResJacAssembly = mParameterListNonlinearSolver.get< bool >( "NLA_combined_res_jac_assembly" );

    // initialize flags
    bool tRebuildJacobian = true;

    // check for convergence
    bool tHardBreak = false;

    // initialize convergence monitoring
    Convergence tConvergence( tRefIts );

    // Declare jacobian matrix for preconditioner
    sol::Dist_Matrix* tJacPrec = tMatFactory.create_matrix( mNonlinearProblem->get_solver_interface(), mNonlinearProblem->get_full_vector()->get_map(), true, true );
    tJacPrec->mat_put_scalar( 0.0 );
    tJacPrec->matrix_global_assembly();

    // Set update preconditioner flag - true bases the preconditioner on the current iteration.
    mLinSolverManager->set_update_preconditioner_flag( true );

    // Get IQI names for trust region solver
    Vector< std::string > tIQINames = mParameterListNonlinearSolver.get< Vector< std::string > >( "NLA_trust_region_objective" );

    // trust region loop
    for ( sint It = 1; It <= tMaxIts; ++It )
    {
        // log solver iteration
        MORIS_LOG_ITERATION();

        // Set trust region size - to be used by linear solver later
        mLinSolverManager->set_trust_region_size( tTrSize );
        // assemble RHS and Jac
        if ( It > 1 )
        {
            tRebuildJacobian = mParameterListNonlinearSolver.get< bool >( "NLA_rebuild_jacobian" );
        }

        // print and store relative residual in logger
        MORIS_LOG_SPEC( "LoadFactor", tLoadFactor );

        gLogger.set_action_data(
                "NonLinearAlgorithm",
                "Trust Region Solver",
                "Solve",
                "LoadFactor",
                tLoadFactor );

        if ( tRemappingStrategy.requires_remapping( It, mMyNonLinSolverManager, tLoadFactor ) )
        {
            mNonlinearProblem->update_fem_model();
        }

        // build residual and jacobian
        if ( It == 1 )
        {
            MORIS_LOG_INFO( "Assembling initial residual and jacobian" );
            mNonlinearProblem->build_linearized_problem( tRebuildJacobian, tCombinedResJacAssembly, It );
        }
        
        // Create copies of tangent stiffness and residual
        mJac = mNonlinearProblem->get_linearized_problem()->get_matrix();
        mGlobalRHS = (mNonlinearProblem->get_linearized_problem()->get_solver_RHS());

        // Copy jacobian matrix into preconditioner matrix
        if ( It == 1 )
        {
            tJacPrec->mat_plus_mat( 1.0, *mJac, 1.0 );

            // Matrix global assembly
            tJacPrec->matrix_global_assembly();

            // Set preconditioner matrix in linear solver
            mLinSolverManager->set_jacobian_for_preconditioner( tJacPrec );
        }


        // Get residual norm
        Vector< real > tNorm = mGlobalRHS->vec_norm2();

        // Declare Cauchy point dist vector and its norm
        sol::Dist_Vector* tCauchyPoint = tMatFactory.create_vector(mNonlinearProblem->get_solver_interface(),mNonlinearProblem->get_full_vector()->get_map(), 1);
        sol::Dist_Vector* tCauchyPointForNewton = tMatFactory.create_vector( mNonlinearProblem->get_solver_interface(), mNonlinearProblem->get_full_vector()->get_map(), 1 );
        sol::Dist_Vector* tSolutionUpdate = tMatFactory.create_vector( mNonlinearProblem->get_solver_interface(), mNonlinearProblem->get_full_vector()->get_map(), 1 );
        //sol::Dist_Vector* tCauchyPoint = tMatFactory.create_vector( mNonlinearProblem->get_solver_interface(), mNonlinearProblem->get_linearized_problem()->get_solver_RHS()->get_map(), 1 );
        tCauchyPoint->vec_put_scalar(0.0);
        tCauchyPointForNewton->vec_put_scalar(0.0);
        tSolutionUpdate->vec_put_scalar(0.0);

        Vector< real > tCauchyPointNorm;
        real tCauchyPointNormSquared;

        // Declare Solution update
        sol::Dist_Vector* tD = tMatFactory.create_vector(mNonlinearProblem->get_solver_interface(),mNonlinearProblem->get_full_vector()->get_map(), 1);
        //sol::Dist_Vector* tD = tMatFactory.create_vector( mNonlinearProblem->get_solver_interface(), mNonlinearProblem->get_linearized_problem()->get_solver_RHS()->get_map(), 1 );
        tD->vec_put_scalar( 0.0 );
        Matrix< DDRMat > tmatD;

        // Get hessian - gradient product (dist vec as well as matrix)
        sol::Dist_Vector* tKg = tMatFactory.create_vector(mNonlinearProblem->get_solver_interface(),mNonlinearProblem->get_full_vector()->get_map(), 1);
        //sol::Dist_Vector* tKg = tMatFactory.create_vector( mNonlinearProblem->get_solver_interface(), mNonlinearProblem->get_linearized_problem()->get_solver_RHS()->get_map(), 1 );
        tKg->vec_put_scalar( 0.0 );

        mJac->mat_vec_product( *mGlobalRHS, *tKg, false );
        Matrix< DDRMat > tmatKg;
        tKg->extract_copy(tmatKg);

        // Premultiply hes-grad prod with grad
        Matrix< DDRMat > tmatGlobalRHS;
        mGlobalRHS->extract_copy( tmatGlobalRHS );
        // real tgKg = 0.0;
        // tKg->vec_transpose_vec( 1.0, mGlobalRHS, 0.0, tgKg );
        Matrix< DDRMat > tgKg = trans(tmatGlobalRHS)*tmatKg;

        // Based on sign of grad-hes-grad product determine the Cauchy solution
        if ( tgKg( 0 ) > 0 )
        {
            real tAlpha = std::pow( norm( tmatGlobalRHS ), 2) / tgKg( 0 );
            //real tAlpha = std::pow( mGlobalRHS->vec_norm2()( 0 ), 2 ) / tgKg;
            tCauchyPoint->vec_plus_vec( -tAlpha, *mGlobalRHS, 0.0);
            tCauchyPointNorm = tCauchyPoint->vec_norm2();
            tCauchyPointNormSquared = std::pow(tCauchyPointNorm( 0 ),2);
            
        }
        else
        {
            real tScaleFact = tTrSize / norm( tmatGlobalRHS );
            //real tScaleFact = tTrSize / mGlobalRHS->vec_norm2()( 0 );
            tCauchyPoint->vec_plus_vec( -tScaleFact, *mGlobalRHS, 0.0);
            tCauchyPointNormSquared = std::pow( tTrSize, 2 ); 
            MORIS_LOG("Negative curvature unpreconditioned cauchy point found");

        }

        // Based on cauchypoint norm squared decide whether to solve linear subproblem or not.
        if (tCauchyPointNormSquared >= std::pow(tTrSize,2))
        {
            MORIS_LOG("Unpreconditioned gradient cauchy point outside trust region");
            tCauchyPoint->scale_vector(tTrSize/std::pow(tCauchyPointNormSquared,0.5));
            tCauchyPointForNewton->vec_plus_vec( -1.0, *tCauchyPoint, 0.0 );

            mNonlinearProblem->get_linearized_problem()->set_free_solver_LHS( tCauchyPointForNewton );
            
            tCauchyPointNormSquared = std::pow( tTrSize, 2 );
            tStepType = "Boundary";
        }
        else
        {
            // Set initial guess for linear solver as current solution
            //mNonlinearProblem->get_linearized_problem()->set_free_solver_LHS( mNonlinearProblem->get_full_vector() );
            // Solve linear system
            this->solve_linear_system(It,tHardBreak);
            
        }

        // Obtain condition number estimate from linear solver
        real tCondEst = mNonlinearProblem->get_linearized_problem()->get_condition_number_estimate();
        MORIS_LOG_SPEC( "Condition Number Estimate", tCondEst );

        // Matrix< DDRMat > testResidual;
        // tCauchyPoint->extract_copy(testResidual);

        // hid_t  tFileID = create_hdf5_file( "Cauchy_Point_Value" );
        // herr_t tStatus = 0;

        // // save the index to ID map to the .hdf5
        // save_matrix_to_hdf5_file( tFileID, "Vec", testResidual, tStatus );

        // close_hdf5_file( tFileID);


        //real tNorCauchy = norm(testResidual);
        //std::cout<<"Cauchy Point Norm: "<<tNorCauchy<<std::endl;
        //Matrix< DDRMat > tSol;
        //(mNonlinearProblem->get_linearized_problem()->get_free_solver_LHS())->extract_copy(tSol);

        // Set preconditioner update flag to false - should be factorized only once per nonlinear solve - unless conv is slow.
        mLinSolverManager->set_update_preconditioner_flag( false );

        bool tAcceptTrSize = false;

        while (tAcceptTrSize == false)
        {
            // Check if assembly had NaNs/ inf
            bool tAssemblyAffectedPreUpdate = mNonlinearProblem->get_solver_interface()->is_assembly_affected();

            // Log solution update (newton step/cauchy step)
            tSolutionUpdate->vec_plus_vec( 1.0, *mNonlinearProblem->get_linearized_problem()->get_full_solver_LHS(), 0.0 );
            
            // Decide which update to use (Cauchy/Newton) based on Dogleg step -- check if full solver stays even after you rebuild system
            tD = this->dogleg_step( (mNonlinearProblem->get_linearized_problem()->get_full_solver_LHS()), 
            tCauchyPoint, tTrSize);
            //tD = this->dogleg_step( ( mNonlinearProblem->get_linearized_problem()->get_free_solver_LHS() ),
            //        tCauchyPoint,
            //        tTrSize );
            tD->extract_copy(tUpdateOld);

            // compute Jd, dJd, and modelObjective
            sol::Dist_Vector* tJd = tMatFactory.create_vector(mNonlinearProblem->get_solver_interface(),mNonlinearProblem->get_full_vector()->get_map(), 1);
            //sol::Dist_Vector* tJd = tMatFactory.create_vector( mNonlinearProblem->get_solver_interface(), mNonlinearProblem->get_linearized_problem()->get_solver_RHS()->get_map(), 1 );
            mJac->mat_vec_product(*tD, *tJd, false);
        
            Matrix< DDRMat > tmatJd;
        
            tD->extract_copy( tmatD );
            tJd->extract_copy( tmatJd );
            mGlobalRHS->extract_copy(tmatGlobalRHS);
            //real tDJd = 0.0;
            //tJd->vec_transpose_vec( 1.0, tD, 0.0, tDJd );
        
            Matrix< DDRMat > tDJd = trans(tmatD) * tmatJd;
            Matrix< DDRMat > tModelObjective = trans(tmatGlobalRHS) * tmatD + 0.5*tDJd;
            //real tRHStD = 0.0;
            //tD->vec_transpose_vec( 1.0, mGlobalRHS, 0.0, tRHStD );
            //real tModelObjective = tRHStD + 0.5 * tDJd;

            // Update full solver LHS with trust region step
            mNonlinearProblem->get_linearized_problem()->set_free_solver_LHS( tD ); 

            // Update solution and Rebuild linear system
            // ( mNonlinearProblem->get_full_vector() )->vec_plus_vec(    //
            //    1.0,
            //   *tD,
            //    1.0 );
             ( mNonlinearProblem->get_full_vector() )->vec_plus_vec(    //
                     1.0,
                     *mNonlinearProblem->get_linearized_problem()->get_full_solver_LHS( tD ),
                     1.0 );
             mNonlinearProblem->build_linearized_problem( tRebuildJacobian, tCombinedResJacAssembly, It );

             bool tAssemblyAffectedPostUpdate = mNonlinearProblem->get_solver_interface()->is_assembly_affected();
             bool tIsConverged = false;
             bool tAssemblyAffected = tAssemblyAffectedPreUpdate || tAssemblyAffectedPostUpdate;

             if ( !tAssemblyAffected )
             {
                 tIsConverged = tConvergence.check_for_convergence(
                         this,
                         It,
                         tMaxIts,
                         tHardBreak );
             }

             // exit if convergence criterion is met
             if ( tIsConverged && tLoadFactor >= 1.0 )
             {
                 MORIS_LOG_INFO( "Number of Iterations (Convergence): %d", It );
                 tConverged = tIsConverged;
                 break;
             }

            // if converged for the given load factor, reevaluate load factor and continue
            if ( tIsConverged && tLoadFactor < 1.0 )
            {
                tConverged = false;
                tIsConverged = false;
                MORIS_LOG_INFO( "Converged for current load factor %1.3e, reevaluating load factor", tLoadFactor );
                // Determine load factor
                tLoadControlStrategy.eval(
                        It,
                        mMyNonLinSolverManager,
                        tLoadFactor );
                // Skip to next iteration with updated load factor - don't want to go into the dogleg step stuff
                continue;
            }
            // check if hard break is triggered or maximum iterations are reached
            if ( tHardBreak or ( It == tMaxIts && tMaxIts > 1 ) )
            {
               MORIS_LOG_INFO( "Number of Iterations (Hard Stop): %d", It );
               break;
            }

            // Compute rho value - To determine whether quadratic subproblem objective reduction matches up with actual objective reduction.
            //mNonlinearProblem->get_solver_interface()->set_requested_IQI_names( tIQIs ); // Need to set IQIs everytime since solution updates?
            mNonlinearProblem->get_solver_interface()->compute_IQI();
            Vector< Matrix< DDRMat > > tIQI = mNonlinearProblem->get_solver_interface()->get_IQI();
            
            //MORIS_LOG_SPEC( "Incremental objective value at this iteration:", (tIQI( 0 )( 0 ) + tIQI( 1 )( 0 ) + tIQI( 2 )( 0 ))  - (tInitIQIVal( 0 )( 0 ) + tInitIQIVal( 1 )( 0 ) + tInitIQIVal( 2 )( 0 )) );
            //MORIS_LOG_SPEC( "Incremental Strain Energy", tIQI( 0 )( 0 ) - tInitIQIVal( 0 )( 0 ) );
            //MORIS_LOG_SPEC( "Incremental External work", tIQI( 1 )( 0 ) - tInitIQIVal( 1 )( 0 ) );
            //MORIS_LOG_SPEC( "Incremental Traction Potential Work", tIQI( 2 )( 0 ) - tInitIQIVal( 2 )( 0 ) );
            //MORIS_LOG_SPEC( "Incremental Bedding Work", tIQI( 3 )( 0 ) - tInitIQIVal( 3 )( 0 ) );
            // Compute rho
            real tActualObjective = 0.0;
            for (uint iIQI = 0; iIQI < tIQIs.size(); iIQI++)
            {
                MORIS_LOG_SPEC( "Incremental objective value for IQI " + tIQINames( iIQI ) + ":", tIQI( iIQI )( 0 ) - tInitIQIVal( iIQI )( 0 ) );
                tActualObjective += tIQI( iIQI )( 0 ) - tInitIQIVal( iIQI )( 0 );
            }
            //real tRho = -( ( tIQI( 0 )( 0 ) + tIQI( 1 )( 0 ) + tIQI( 2 )( 0 ) ) - ( tInitIQIVal( 0 )( 0 ) + tInitIQIVal( 1 )( 0 ) + tInitIQIVal( 2 )( 0 ) ) ) / ( -tModelObjective( 0 ) );
            real tRho = -( tActualObjective ) / ( -tModelObjective( 0 ) );
            //real tRho = -( tActualObjective ) / ( -tModelObjective );
            //real tIQIVal = tIQI(0)(0) ;//+ tIQI(1)(0) + tIQI(2)(0);
            //real tRho = -(tIQIVal - (tInitialIQI( 0 )( 0 )))/(-tModelObjective(0));
            // if ( tRho < 0.0 )
            // {
            //     tModelObjective = -tModelObjective;
            //     tRho = -((tIQI( 0 )( 0 ) - tIQI( 1 )( 0 ) + tIQI( 2 )( 0 ))  - (tInitIQIVal( 0 )( 0 ) - tInitIQIVal( 1 )( 0 ) + tInitIQIVal( 2 )( 0 )))/(-tModelObjective( 0 ));
            //     MORIS_LOG("Positive model objective increase - debug if you see this") ;
            // }

            // Update trust region size
            // Get convergence reason from KSP
            //if ( ( tIQI( 0 )( 0 ) - tIQI( 1 )( 0 ) + tIQI( 2 )( 0 ) ) - ( tInitIQIVal( 0 )( 0 ) - tInitIQIVal( 1 )( 0 ) + tInitIQIVal( 2 )( 0 ) ) > 0 && std::abs(( tIQI( 0 )( 0 ) - tIQI( 1 )( 0 ) + tIQI( 2 )( 0 ) ) - ( tInitIQIVal( 0 )( 0 ) - tInitIQIVal( 1 )( 0 ) + tInitIQIVal( 2 )( 0 ) )) < 1e-08)
            //{
            //    tRho = -tRho;
            //}

                Vector< real > tSolNorm = tD->vec_norm2();
            
            // Reset the steptype before going in
            
            if ( mLinSolverManager->get_conv_reason() )    // || (tSolNorm(0) >= (0.999*tTrSize)))  tTrSize - tSolNorm( 0 ) < 1e-07 && tTrSize - tSolNorm( 0 ) >= 0.0 )
            {
                tStepType = "Boundary";
                MORIS_LOG_INFO("KSP converged - Boundary step");
            }
            //else
            //{
            //    tStepType = "Interior";
            //    MORIS_LOG_INFO("KSP converged");
            //}
            if (!(tRho >= mParameterListNonlinearSolver.get< real >("NLA_trust_region_eta2")) || tAssemblyAffected)
            {
                tTrSize = mParameterListNonlinearSolver.get< real >("NLA_trust_region_t1") * tTrSize; 
                mLinSolverManager->set_trust_region_size( tTrSize );

                if ( mNonlinearProblem->get_solver_interface()->is_assembly_affected() )
                {
                    MORIS_LOG_INFO("NaN/Inf detected in assembly. Shrinking Trust region size.");
                }

            }
            else if ((tRho > mParameterListNonlinearSolver.get< real >("NLA_trust_region_eta3")) && (tStepType == "Boundary"))
            { 
                tTrSize = mParameterListNonlinearSolver.get< real >("NLA_trust_region_t2") * tTrSize;
                mLinSolverManager->set_trust_region_size( tTrSize );
                tStepType = "Interior";
            }
            
            // Compute updated residual norm
            Vector< real > tNormNew = mGlobalRHS->vec_norm2();

            bool tWillAccept = false;

            if (((tRho >= mParameterListNonlinearSolver.get< real >("NLA_trust_region_eta1") ) || ((tRho >= 0.0) && ( tNormNew( 0 ) < tNorm( 0 ) ))) && !tAssemblyAffected) 
            {
                tInitIQIVal = tIQI;
                tWillAccept = true;
                tAcceptTrSize = true;
                tStepType = "Interior";
            }

            if ( tWillAccept == false )
            {
                // revert back to the previous iteration solution
                ( mNonlinearProblem->get_full_vector() )->vec_plus_vec(    //
                -1.0,
                *mNonlinearProblem->get_linearized_problem()->get_full_solver_LHS( tD ),
                1.0 );

                mNonlinearProblem->get_linearized_problem()->set_free_solver_LHS( tSolutionUpdate );

                // ( mNonlinearProblem->get_full_vector() )->vec_plus_vec(    //
                //-1.0,
                //*tD,
                //1.0 );

                MORIS_LOG_INFO("Trust region solver iteration not accepted. Rebuilding linear system");
                mNonlinearProblem->build_linearized_problem( tRebuildJacobian, tCombinedResJacAssembly, It );

                if ( tAssemblyAffected )
                {
                    MORIS_LOG_INFO("Nan/Inf detected in assembly. Rebuilding linear system and resetting assembly affected flag");
                    //mNonlinearProblem->get_solver_interface()->reset_assembly_affected_flag();
                }

                tStepType = "Boundary";
            
            }


        }

        if ( tConverged )
        {
            MORIS_LOG( "Trust region solver converged ");
            
            break;
        }



        
        //tD->extract_copy(tUpdateOld);

        //std::cout<<"Print out values"<<tSol(0);

          

    }
    //Matrix< DDRMat > tUpdate;
    //mNonlinearProblem->get_linearized_problem()->get_full_solver_LHS()->extract_copy(tUpdate);
    if (tConverged ==  false)
    {
        MORIS_LOG("Trust region solver failed to converge. Try again");
    }

    // mNonlinearProblem->get_solver_interface()->compute_IQI();
    // Vector< Matrix< DDRMat > > tFinalIQIVal = mNonlinearProblem->get_solver_interface()->get_IQI();
    // MORIS_LOG_INFO( "Final Objective 1 value: %f", ( tFinalIQIVal( 0 )( 0 ) ) );
    // MORIS_LOG_INFO( "Final Objective 2 value: %f", ( tFinalIQIVal( 1 )( 0 ) ) );
    // MORIS_LOG_INFO( "Final Objective 3 value: %f", ( tFinalIQIVal( 2 )( 0 ) ) );
    mNonlinearProblem->get_solver_interface()->set_trust_region_flag( false );

    // Compute IQI values at the end of the trust region solve
   

    //std::cout<<"Print out values"<<tUpdate(0);
    //std::cout<<"Print out values"<<tUpdateOld(0);
    
       
}    // end trust-region algorithm

//--------------------------------------------------------------------------------------------------------------------------
/*Trust_Region_Minimizer_Output Trust_Region_Solver::solver_trust_region_minimizer_system( Matrix< DDRMat > &aX,
                                                                Matrix< DDRMat > &aR,                                                                
                                                                real &aTrSize,
                                                                Nonlinear_Problem *aNonlinearProblem )                 
{
    // Preallocate z vectors
    Matrix< DDRMat > tZ( aX.n_rows(), aX.n_cols() , 0.0 );

    Matrix< DDRMat > tResNormSq = trans(aR) * aR;

    // Exit criteria with preconditioner
    real tCGInexactRelTol = mParameterListNonlinearSolver.get< moris::real >( "CG_INEXACT_REL_TOL" );
    real tCGTol           = mParameterListNonlinearSolver.get< moris::real >( "CG_TOL" );
    real tCGTolSquared    = std::max( tCGInexactRelTol * tCGInexactRelTol * ( tResNormSq(0) ), tCGTol * tCGTol );

    if ( tResNormSq( 0 ) < tCGTolSquared)
    {
        //  we can return
        Trust_Region_Minimizer_Output tOutput;
        tOutput.mZ = tZ;
        tOutput.mQ = tZ;
        tOutput.mStepType = "Interior" ;
        return tOutput;
    }

    // Preconditioner r product
    Matrix< DDRMat > tPr ;//= //this->mult_with_preconditioner( tR );
    
    // compute d
    Matrix< DDRMat > tD = -tPr;

    // Compute Cauchy point
    Matrix< DDRMat > tQ = tD;

    // Compute r , prec, r product
    Matrix< DDRMat > tRPr = trans( aR ) * tPr;

    // Preallocate zz and zd
    real tZz = 0.0;
    real tZd = 0.0;
    real tDd;

    // Get max number of CG iterations
    moris::uint tMaxCGIts = mParameterListNonlinearSolver.get< moris::sint >( "NLA_max_cg_iter" );

    // Decide which zz to use based on whether use preconditioned inner products or not
    if ( mParameterListNonlinearSolver.get< bool >( "NLA_use_preconditioned_inner_products" ) )
    {
        real tDd = tRPr( 0 );
    }
    else
    {
        Matrix< DDRMat > tDsq = trans( tD ) * tD;
        real tDd = tDsq( 0 );
        
    }

    // start CG iterations
    for ( uint iCGIters = 0; iCGIters < tMaxCGIts; iCGIters++ )
    {
        // Compute curvature
        Matrix< DDRMat > tCurvature = trans( tD ) * ( mJac->mat_vec_product( tD ) );

        // compute alpha
        real tAlpha = tRPr( 0 ) / tCurvature(0);

        // interim z value
        Matrix< DDRMat > tZNp1 = tZ + tAlpha * tD;
        real tZzNp1 = this->update_step_length_squared( tAlpha, tZz, tZd, tCurvature(0) );

        // If point of negative curvature, we are done
        if ( tCurvature(0) <= 0.0 )
        {
            Matrix< DDRMat > tZOut = this->project_to_boundary_with_coeffs( tZ, tD, aTrSize, tZz, tZd, tDd );
            
            return {tZOut, tQ, "Negative Curvature"};
            MORIS_LOG_INFO( "Number of CG iterations %d", iCGIters + 1 );
        }
        
        // If point is outside trust region, we need to project it back
        else if ( tZzNp1 > aTrSize * aTrSize )
        {
            // Project z back to boundary
            Matrix< DDRMat > tZOut = this->project_to_boundary_with_coeffs( tZ, tD, aTrSize, tZz, tZd, tDd );
            
            // Update step type
            Trust_Region_Minimizer_Output tOutput;
            tOutput.mZ = tZOut;
            tOutput.mQ = tQ;
            tOutput.mStepType = "Boundary" ;
            return tOutput;
            //return {tZOut, tQ, "Boundary"};
            MORIS_LOG_INFO( "Number of CG iterations %d", iCGIters + 1 );
        }

        // Assign new z
        tZ = tZNp1;
        
        // Update value of r
        aR += tAlpha * this->hessian_vector_product( tD );

        // Update preconditioner r product
        tPr = ( aR );

        // Update r, Pr, r product
        Matrix< DDRMat > tRPrNp1 = trans( aR ) * tPr;

        // Exit if r is small enough
        if ( norm( aR )*norm( aR )* < tCGTolSquared )
        {
            //  we can return
            Trust_Region_Minimizer_Output tOutput;
            tOutput.mZ = tZ;
            tOutput.mQ = tQ;
            tOutput.mStepType = "Interior" ;
            return tOutput;
            
            MORIS_LOG_INFO( "Number of CG iterations %d", tMaxCGIts );
        }

        // Update beta
        real tBeta = tRPrNp1( 0 ) / (tRPr)(0);
        tRPr = tRPrNp1;
        
        // Update d
        tD = -tPr + tBeta * tD;

        // Update zz
        tZz = tZzNp1;
        
        // Compute new zd and dd
        if ( mParameterListNonlinearSolver.get< bool >( "NLA_use_preconditioned_inner_products" ) )
        {       
            std::tie( tZd, tDd ) = this->cg_inner_products_preconditioned( tAlpha, tBeta, tZd, tDd, tRPr(0), tZ, tD );
        }
        else
        {
            std::tie( tZd, tDd ) = this->cg_inner_products_unpreconditioned( tZ, tD );
        }

    }// end loop over CG iterations

    // If we reach here, we have not converged, so we return the last z and q
    Trust_Region_Minimizer_Output tOutput;
    tOutput.mZ = tZ;
    tOutput.mQ = tQ;
    tOutput.mStepType = "Interior_" ;
    return tOutput;
    //return {tZ, tQ, "Interior_"};
    MORIS_LOG_INFO( "Number of CG iterations %d", tMaxCGIts );
}    */
//--------------------------------------------------------------------------------------------------------------------------
void Trust_Region_Solver::solve_linear_system(
        sint& aIter,
        bool& aHardBreak )
{
    // Solve linear system
    mLinSolverManager->solver_linear_system( mNonlinearProblem->get_linearized_problem(), aIter );
    
}

//--------------------------------------------------------------------------------------------------------------------------
void Trust_Region_Solver::get_full_solution( moris::Matrix< DDRMat > &LHSValues )
{
    mNonlinearProblem->get_full_vector()->extract_copy( LHSValues );
}

//--------------------------------------------------------------------------------------------------------------------------
void Trust_Region_Solver::get_solution( moris::Matrix< DDRMat > &LHSValues )
{
    mNonlinearProblem->get_full_vector()->extract_copy( LHSValues );
}
//--------------------------------------------------------------------------------------------------------------------------
void Trust_Region_Solver::extract_my_values(
        const uint&                 aNumIndices,
        const Matrix< DDSMat >&     aGlobalBlockRows,
        const uint&                 aBlockRowOffsets,
        Vector< Matrix< DDRMat > >& LHSValues )
{
    mNonlinearProblem->get_full_vector()->extract_my_values( aNumIndices, aGlobalBlockRows, aBlockRowOffsets, LHSValues );
}

//--------------------------------------------------------------------------------------------------------------------------
sol::Dist_Vector* Trust_Region_Solver::preconditioned_project_to_boundary( sol::Dist_Vector* aZ,
                                                              sol::Dist_Vector* aD,
                                                              sol::Dist_Vector* aDnew,
                                                              real          &aTrSize,
                                                              real          &aZz)
                                                
{
    // find tau s.t. (z + tau*d)^2 = trSize^2

    //Matrix< DDRMat > tPd = (aD);
    Matrix< DDRMat > tD;
    Matrix< DDRMat > tZ;
    aD->extract_copy(tD);
    aZ->extract_copy(tZ);
    
    Matrix< DDRMat > tDd = trans( tD ) * tD;
    Matrix< DDRMat > tZd = trans( tZ ) * tD;

    moris::real tTau = ( std::pow( (aTrSize * aTrSize - aZz ) * tDd(0) + tZd(0) * tZd(0), 0.5 ) - tZd(0) ) / tDd(0);

    aDnew->vec_plus_vec( 1.0, *aZ, 0.0 );
    //return aZ + tTau * aD;
    aDnew->vec_plus_vec( tTau, *aD, 1.0 );
    return aDnew;
}

//--------------------------------------------------------------------------------------------------------------------------
// Matrix< DDRMat > Trust_Region_Solver::project_to_boundary_with_coeffs( Matrix< DDRMat > &aZ,
//                                                                        Matrix< DDRMat > &aD,
//                                                                        real          &aTrSize,
//                                                                        real          &aZz,
//                                                                        real          &aZd,
//                                                                        real          &aDd    )
                                                
// {
//     // find tau s.t. (z + tau*d)^2 = trSize^2

//     real tTau = ( std::pow( (aTrSize*aTrSize - aZz)*aDd + aZd*aZd, 0.5 ) - aZd ) / aDd;

//     return aZ + tTau * aD;
// }
//--------------------------------------------------------------------------------------------------------------------------
// real Trust_Region_Solver::update_step_length_squared( real          &aAlpha,
//                                                       real          &aZz,
//                                                       real          &aZd,
//                                                       real          &aDd )
                                                
// {
//     return aZz + 2.0*aAlpha*aZd + aAlpha*aAlpha*aDd;
// }
//--------------------------------------------------------------------------------------------------------------------------
// std::tuple< real, real > Trust_Region_Solver::cg_inner_products_unpreconditioned( Matrix< DDRMat >         &aZ,
//                                                                                   Matrix< DDRMat >         &aD )
                                                
// {
//     Matrix< DDRMat > tZd = trans(aZ) * aD;
//     Matrix< DDRMat > tDd = trans(aD) * aD;

//     return std::make_tuple(tZd( 0 ), tDd( 0 ));
// }
//--------------------------------------------------------------------------------------------------------------------------
// std::tuple< real, real > Trust_Region_Solver::cg_inner_products_preconditioned(   real         &aAlpha,
//                                                                                   real         &aBeta,
//                                                                                   real         &aZd,
//                                                                                   real         &aDd,
//                                                                                   real         &aRPr,
//                                                                                   Matrix< DDRMat > &aZ,
//                                                                                   Matrix< DDRMat > &aD )
                                                
// {
//     // recurrence formulas from Gould et al. doi:10.1137/S1052623497322735
//     aZd = aBeta * ( aZd + aAlpha * aDd );
//     aDd = aRPr + ( aBeta * aBeta * aDd ) ;

//     return std::make_tuple(aZd, aDd);

// }

//--------------------------------------------------------------------------------------------------------------------------
sol::Dist_Vector* Trust_Region_Solver::dogleg_step(sol:: Dist_Vector* aZ,
                                                  sol:: Dist_Vector*  aQ,
                                                  real          &aTrSize)
                                                                                   
                                                
{
    //Matrix< DDRMat > tCc = trans( aQ ) * aQ;
    //Matrix< DDRMat > tNn = trans( aZ ) * aZ;

    sol::Matrix_Vector_Factory tMatFactory(sol::MapType::Petsc);
    sol::Dist_Vector* tD = tMatFactory.create_vector( mNonlinearProblem->get_solver_interface(), aZ->get_map(), 1 );
    sol::Dist_Vector* tZrev = tMatFactory.create_vector( mNonlinearProblem->get_solver_interface(), aZ->get_map(), 1 );
    tD->vec_put_scalar( 0.0 );

    Vector< real > tCc = aQ->vec_norm2();
    Vector< real > tNn = aZ->vec_norm2();
    real tTrustRegionSizeSq = aTrSize * aTrSize;


    // If cauchy point is outside trust region, we need to project it back
    if ( std::pow(tCc(0),2) > tTrustRegionSizeSq )
    {
        // Project cauchy point back to boundary
        MORIS_LOG_INFO( "Cauchy point outside trust region at dist = %f", std::sqrt( tCc(0) ) );
        //aQ = ( aTrSize / std::sqrt( tCc(0) ) ) * aQ;
        tD->vec_plus_vec(aTrSize / tCc(0), *aQ, 0.0);
        return tD;
    }
    if ( std::pow(tCc(0),2) > std::pow(tNn(0),2) )
    {
        // Likely due to inaccurate preconditioner
        MORIS_LOG_INFO( "Cauchy point outside newton, check preconditioner" );
        tD->vec_plus_vec(1.0, *aQ, 0.0);
        return tD;
    }
    // If Newton point is outside trust region, project it back.
    if ( std::pow(tNn(0),2) > tTrustRegionSizeSq )
    {
        real tCCrev = std::pow( tCc(0), 2);
        aZ->vec_plus_vec(-1.0, *aQ, -1.0);
        this->preconditioned_project_to_boundary( aQ, aZ, tZrev, aTrSize, tCCrev );
        tD->vec_plus_vec(1.0, *tZrev, 0.0);

        return tD;
    }

    tD->vec_plus_vec(-1.0, *aZ, 0.0);

    return tD;

}
// void Trust_Region_Solver::build_preconditioner( Nonlinear_Problem *aNonlinearProblem )
// {
//     // Get Hessian of objective (tangent stiffness matrix)
//     //sol::Dist_Matrix tJac = this->mJac;
// }


//--------------------------------------------------------------------------------------------------------------------------
// void Trust_Region_Solver::initialize_variables( Nonlinear_Problem *aNonlinearProblem )
// {
//     mNonlinearProblem = aNonlinearProblem;

//     std::cout <<" Initializing variables \n";

//     bool tRebuildJacobian = true;
//     sint tDummy           = 1;

//     mNonlinearProblem->build_linearized_problem( tRebuildJacobian, false, tDummy );    // build the linearized problem
                         
//     mGlobalRHS = mNonlinearProblem->get_linearized_problem()->get_solver_RHS();    // set pointer to RHS
//     mJac       = mNonlinearProblem->get_linearized_problem()->get_matrix();        // set pointer to jacobian matrix

//     // Solve to get initial solution
//     //mLinSolverManager->solver_linear_system( mNonlinearProblem->get_linearized_problem(), tDummy );   
// }
//--------------------------------------------------------------------------------------------------------------------------

