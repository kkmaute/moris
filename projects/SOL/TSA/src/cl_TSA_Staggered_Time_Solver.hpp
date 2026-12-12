/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_TSA_Staggered_Time_Solver.hpp
 *
 */

#ifndef MORIS_DISTLINALG_CL_TSA_STAGGERED_TIME_SOLVER_HPP_
#define MORIS_DISTLINALG_CL_TSA_STAGGERED_TIME_SOLVER_HPP_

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
         * @brief Compose forward solves from two time-subsolvers; adjoints are unsupported.
         */
        class Staggered_Time_Solver : public Time_Solver_Algorithm
        {
          private:
            /**
             * @brief Run one ordered pass over the two configured time-subsolvers.
             * @param[in,out] aFullVector Forward-state pointers shared by both subsolvers.
             */
            void solve_staggered_time_system( Vector< sol::Dist_Vector* >& aFullVector );

          public:
            //-------------------------------------------------------------------------------
            /**
             * @brief Construct the algorithm with default time-stepping parameters.
             */
            Staggered_Time_Solver() {};

            //-------------------------------------------------------------------------------
            /**
             * @brief Construct the algorithm with user-supplied parameters.
             * @param[in] aParameterlist Time-stepping configuration.
             */
            Staggered_Time_Solver( const Parameter_List& aParameterlist )
                    : Time_Solver_Algorithm( aParameterlist ) {};

            //-------------------------------------------------------------------------------

            //        ~Staggered_Time_Solver(){};

            //-------------------------------------------------------------------------------
            /**
             * @brief Run the configured forward time-subsolvers.
             * @param[in,out] aFullVector Shared forward-state pointers.
             */
            void solve( Vector< sol::Dist_Vector* >& aFullVector ) override;

            /**
             * @brief Report an error because staggered time-solver adjoints are unsupported.
             * @param[in,out] aFullVector Unused vector list.
             * @param[in,out] aAdjointTimeCoupling Unused temporal RHS.
             */
            void solve(
                    Vector< sol::Dist_Vector* >& aFullVector,
                    sol::Dist_Vector&            aAdjointTimeCoupling ) override;

            //-------------------------------------------------------------------------------
        };
    }    // namespace tsa
}    // namespace moris

#endif /* MORIS_DISTLINALG_CL_TSA_STAGGERED_TIME_SOLVER_HPP_ */
