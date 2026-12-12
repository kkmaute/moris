/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_TSA_Monolithic_Time_Solver.hpp
 *
 */

#ifndef MORIS_DISTLINALG_CL_TSA_MONOLITHIC_TIME_SOLVER_HPP_
#define MORIS_DISTLINALG_CL_TSA_MONOLITHIC_TIME_SOLVER_HPP_

#include "cl_TSA_Time_Solver_Algorithm.hpp"

namespace moris
{
    namespace sol
    {
        class Dist_Vector;
    }
    class Solver_Interface;

    namespace tsa
    {
        /**
         * @brief Forward time stepping and transient adjoint solves for one coupled system.
         */
        class Monolithic_Time_Solver : public Time_Solver_Algorithm
        {
          private:
            /**
             * @brief Solve the forward time slabs and commit converged history.
             * @param[in,out] aFullVector Forward-state pointers; entry 0 is the initial state.
             */
            void solve_monolithic_time_system( Vector< sol::Dist_Vector* >& aFullVector );

            /**
             * @brief Sweep adjoints backwards and update the coupling RHS between slabs.
             * @param[in,out] aFullAdjointVector Current adjoint at entry 0; saved later-slab adjoint at entry 1.
             * @param[in,out] aAdjointTimeCoupling Temporal RHS, initially zero for the terminal slab.
             * @pre The forward trajectory and sensitivity solver are available.
             */
            void solve_implicit_DqDs(
                    Vector< sol::Dist_Vector* >& aFullAdjointVector,
                    sol::Dist_Vector&            aAdjointTimeCoupling );

            /**
             * @brief Current continuation/load-factor value.
             */
            moris::real mLambdaInc = 0;

          public:
            //-------------------------------------------------------------------------------
            /**
             * @brief Construct the algorithm with default time-stepping parameters.
             */
            Monolithic_Time_Solver() {};

            //-------------------------------------------------------------------------------
            /**
             * @brief Construct the algorithm with user-supplied parameters.
             * @param[in] aParameterlist Time-stepping configuration.
             */
            Monolithic_Time_Solver( const Parameter_List& aParameterlist )
                    : Time_Solver_Algorithm( aParameterlist ) {};

            //-------------------------------------------------------------------------------

            //        ~Monolithic_Time_Solver(){};

            //-------------------------------------------------------------------------------
            /**
             * @brief Run the forward time-stepping solve.
             * @param[in,out] aFullVector Forward-state pointers; entry 0 is the initial state.
             * @pre The time solver is in forward-analysis mode.
             */
            void solve( Vector< sol::Dist_Vector* >& aFullVector ) override;

            /**
             * @brief Run the reverse transient sensitivity solve.
             * @param[in,out] aFullVector Current and saved later-slab adjoint pointers.
             * @param[in,out] aAdjointTimeCoupling Temporal RHS, initialized to zero before the sweep.
             * @pre Sensitivity mode and a stored forward trajectory.
             */
            void solve(
                    Vector< sol::Dist_Vector* >& aFullVector,
                    sol::Dist_Vector&            aAdjointTimeCoupling ) override;

            //-------------------------------------------------------------------------------

            /**
             * @brief Assign the continuation/load factor to the algorithm and nonlinear problem.
             * @param[in] aLambdaInc New value, replacing the previous setting.
             */
            void set_lambda_increment( moris::real aLambdaInc ) override;

            //-------------------------------------------------------------------------------

            /**
             * @brief Get the current continuation/load factor.
             * @return Last assigned value, initially zero.
             */
            moris::real get_new_lambda() override;
        };
    }    // namespace tsa
}    // namespace moris
#endif /* MORIS_DISTLINALG_CL_TSA_MONOLITHIC_TIME_SOLVER_HPP_ */
