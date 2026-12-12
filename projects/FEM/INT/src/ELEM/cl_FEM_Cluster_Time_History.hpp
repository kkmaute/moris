/* Copyright (c) 2026 University of Colorado. Licensed under the MIT license. */
#ifndef MORIS_CL_FEM_CLUSTER_TIME_HISTORY_HPP
#define MORIS_CL_FEM_CLUSTER_TIME_HISTORY_HPP

#include <cmath>
#include <map>
#include <string>
#include <utility>
#include <variant>
#include "cl_Matrix.hpp"
#include "linalg_typedefs.hpp"

namespace moris::fem
{
    /**
     * Named, cluster-local accepted history with explicit trial/commit semantics.
     * A variable stores either spatial coefficients or integration-point states.
     * Stage complete snapshots on every trial evaluation; assembly must not clear
     * accepted history. Names, payload layouts and point numbering remain fixed
     * until clear(); mesh/quadrature changes require an explicit state transfer.
     */
    class Cluster_Time_History
    {
      public:
        // The element index is local to this cluster; the point index is local
        // to that integration element. Variable names distinguish models/IWGs.
        using Point                    = std::pair< uint, uint >;
        using Integration_Point_Values = std::map< Point, Matrix< DDRMat > >;

      private:
        using Payload = std::variant< Matrix< DDRMat >, Integration_Point_Values >;

        struct State
        {
            real    start;
            Payload values;
        };

        std::map< std::string, std::map< real, State > >                               mCommitted;
        std::map< std::string, std::pair< real, State > >                              mTrial;
        std::map< std::string, std::map< real, std::map< Point, Matrix< DDRMat > > > > mAdjoint;

        // Validate before changing any storage, including when errors throw.
        static void
        validate_values( const Payload& aValues )
        {
            if ( const auto* tCoefficients = std::get_if< Matrix< DDRMat > >( &aValues ) )
            {
                MORIS_ERROR( tCoefficients->numel() > 0, "Cluster time history: empty coefficient state." );
                return;
            }

            const auto& tPoints = std::get< Integration_Point_Values >( aValues );
            MORIS_ERROR( !tPoints.empty(), "Cluster time history: empty integration-point state." );
            for ( const auto& tPoint : tPoints )
            {
                MORIS_ERROR( tPoint.second.numel() > 0, "Cluster time history: empty state at an integration point." );
            }
        }

        static void
        validate_shape( const Matrix< DDRMat >& aOld, const Matrix< DDRMat >& aNew )
        {
            MORIS_ERROR( aOld.n_rows() == aNew.n_rows() && aOld.n_cols() == aNew.n_cols(),
                    "Cluster time history: state shape changed within a trajectory." );
        }

        static void
        validate_layout( const Payload& aOld, const Payload& aNew )
        {
            MORIS_ERROR( aOld.index() == aNew.index(),
                    "Cluster time history: a variable cannot switch storage representation." );
            if ( const auto* tCoefficients = std::get_if< Matrix< DDRMat > >( &aOld ) )
            {
                validate_shape( *tCoefficients, std::get< Matrix< DDRMat > >( aNew ) );
                return;
            }

            const auto& tOld = std::get< Integration_Point_Values >( aOld );
            const auto& tNew = std::get< Integration_Point_Values >( aNew );
            MORIS_ERROR( tOld.size() == tNew.size(), "Cluster time history: integration-point layout changed." );
            for ( const auto& tPoint : tOld )
            {
                const auto tEntry = tNew.find( tPoint.first );
                MORIS_ERROR( tEntry != tNew.end(), "Cluster time history: integration-point layout changed." );
                validate_shape( tPoint.second, tEntry->second );
            }
        }

        const State&
        state( const std::string& aName, real aEnd ) const
        {
            const auto tVariable = mCommitted.find( aName );
            MORIS_ERROR( tVariable != mCommitted.end(), "Cluster time history: unknown variable." );
            const auto tState = tVariable->second.find( aEnd );
            MORIS_ERROR( tState != tVariable->second.end(), "Cluster time history: missing slab." );
            return tState->second;
        }

        void
        initialize_state( const std::string& aName, real aTime, Payload aValues )
        {
            MORIS_ERROR( !aName.empty() && std::isfinite( aTime ), "Cluster time history: invalid initial name/time." );
            validate_values( aValues );
            MORIS_ERROR( mCommitted.count( aName ) == 0 && mTrial.count( aName ) == 0,
                    "Cluster time history: variable already initialized or staged." );
            mCommitted[ aName ].emplace( aTime, State{ aTime, std::move( aValues ) } );
        }

        void
        stage_state( const std::string& aName, real aStart, real aEnd, Payload aValues )
        {
            MORIS_ERROR( !aName.empty() && std::isfinite( aStart ) && std::isfinite( aEnd ) && aEnd > aStart,
                    "Cluster time history requires a name and a finite positive slab duration." );
            validate_values( aValues );

            const auto tVariable = mCommitted.find( aName );
            if ( tVariable != mCommitted.end() )
            {
                MORIS_ERROR( tVariable->second.rbegin()->first == aStart,
                        "Cluster time history: slabs must be committed once in chronological order." );
                validate_layout( tVariable->second.rbegin()->second.values, aValues );
            }

            const auto tTrial = mTrial.find( aName );
            if ( tTrial != mTrial.end() )
            {
                MORIS_ERROR( tTrial->second.first == aEnd && tTrial->second.second.start == aStart,
                        "Cluster time history: rollback the trial before changing its time slab." );
                validate_layout( tTrial->second.second.values, aValues );
            }

            // Own a snapshot: later changes to the caller's matrix/map cannot
            // modify this trial or any previously accepted state.
            mTrial[ aName ] = { aEnd, { aStart, std::move( aValues ) } };
        }

      public:
        void
        clear()
        {
            mCommitted.clear();
            mTrial.clear();
            clear_adjoint();
        }

        void
        clear_adjoint()
        {
            mAdjoint.clear();
        }

        // Optional accepted initial state (for example, zero plastic strain).
        // DG velocity can still supply its initial condition through its IWG.
        void
        initialize( const std::string& aName, real aTime, const Matrix< DDRMat >& aValues )
        {
            initialize_state( aName, aTime, aValues );
        }

        void
        initialize( const std::string& aName, real aTime, const Integration_Point_Values& aValues )
        {
            initialize_state( aName, aTime, aValues );
        }

        void
        stage( const std::string& aName, real aStart, real aEnd, const Matrix< DDRMat >& aValues )
        {
            stage_state( aName, aStart, aEnd, aValues );
        }

        // Replace the complete trial point set on each Newton evaluation. Read
        // the preceding committed snapshot when calculating a new trial state,
        // so an unconverged iterate never becomes the constitutive initial state.
        void
        stage( const std::string& aName, real aStart, real aEnd, const Integration_Point_Values& aValues )
        {
            stage_state( aName, aStart, aEnd, aValues );
        }

        void
        rollback( const std::string& aName )
        {
            mTrial.erase( aName );
        }

        void
        commit( const std::string& aName )
        {
            auto tTrial = mTrial.find( aName );
            MORIS_ERROR( tTrial != mTrial.end(), "Cluster time history: no staged state." );
            auto& tHistory = mCommitted[ aName ];
            MORIS_ERROR( tHistory.empty() || tHistory.rbegin()->first == tTrial->second.second.start,
                    "Cluster time history: slabs must be committed once in chronological order." );
            tHistory.emplace( tTrial->second.first, std::move( tTrial->second.second ) );
            mTrial.erase( tTrial );
        }

        const Matrix< DDRMat >&
        values( const std::string& aName, real aEnd ) const
        {
            const auto* tValues = std::get_if< Matrix< DDRMat > >( &state( aName, aEnd ).values );
            MORIS_ERROR( tValues != nullptr, "Cluster time history: requested coefficients from an integration-point state." );
            return *tValues;
        }

        const Integration_Point_Values&
        integration_point_values( const std::string& aName, real aEnd ) const
        {
            const auto* tValues = std::get_if< Integration_Point_Values >( &state( aName, aEnd ).values );
            MORIS_ERROR( tValues != nullptr, "Cluster time history: requested integration points from a coefficient state." );
            return *tValues;
        }

        const Matrix< DDRMat >&
        values( const std::string& aName, real aEnd, Point aPoint ) const
        {
            const auto& tPoints = integration_point_values( aName, aEnd );
            const auto  tEntry  = tPoints.find( aPoint );
            MORIS_ERROR( tEntry != tPoints.end(), "Cluster time history: missing integration point." );
            return tEntry->second;
        }

        real
        start( const std::string& aName, real aEnd ) const
        {
            return state( aName, aEnd ).start;
        }

        void
        set_adjoint( const std::string& aName, real aTime, Point aPoint, const Matrix< DDRMat >& aValue )
        {
            mAdjoint[ aName ][ aTime ][ aPoint ] = aValue;
        }

        Matrix< DDRMat >
        take_adjoint( const std::string& aName, real aTime, Point aPoint )
        {
            // A missing contribution is a read-only lookup: reverse assembly
            // may request points/times for which no carry was ever staged.
            auto tVariable = mAdjoint.find( aName );
            if ( tVariable == mAdjoint.end() )
            {
                return {};
            }

            auto tTime = tVariable->second.find( aTime );
            if ( tTime == tVariable->second.end() )
            {
                return {};
            }

            auto tEntry = tTime->second.find( aPoint );
            if ( tEntry == tTime->second.end() )
            {
                return {};
            }

            Matrix< DDRMat > tValue = std::move( tEntry->second );
            tTime->second.erase( tEntry );

            // Prune only consumed adjoint storage. Other points/times and the
            // committed forward trajectory remain available to the reverse sweep.
            if ( tTime->second.empty() )
            {
                tVariable->second.erase( tTime );

                if ( tVariable->second.empty() )
                {
                    mAdjoint.erase( tVariable );
                }
            }

            return tValue;
        }
    };
}    // namespace moris::fem
#endif
