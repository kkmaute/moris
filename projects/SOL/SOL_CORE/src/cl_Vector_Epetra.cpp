/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_Vector_Epetra.cpp
 *
 */

#include "cl_Vector_Epetra.hpp"

#include <algorithm>
#include <memory>
#include <string>

#include "cl_Communication_Tools.hpp"
#include "Epetra_Import.h"
#include "Epetra_MultiVector.h"
#include "fn_print.hpp"

using namespace moris;

//----------------------------------------------------------------------------------------------

Vector_Epetra::Vector_Epetra(
        sol::Dist_Map* aMapClass,
        const sint     aNumVectors,
        bool           aPointMap,
        bool           aManageMap )
        : sol::Dist_Vector( aManageMap )
        , mVecBuildWithPointMap( aPointMap )
{
    // store map as Epetra map
    mMap = reinterpret_cast< Map_Epetra* >( aMapClass );

    // store number of columns for multi-column vectors
    mNumVectors = aNumVectors;

    // Build Epetra Vector
    if ( aPointMap )
    {
        mEpetraVector = new Epetra_FEVector( *aMapClass->get_epetra_point_map(), aNumVectors );
    }
    else
    {
        mEpetraVector = new Epetra_FEVector( *aMapClass->get_epetra_map(), aNumVectors );
    }

    // Get pointer to MultiVector values
    mValuesPtr = mEpetraVector->Values();
}
//----------------------------------------------------------------------------------------------

Vector_Epetra::~Vector_Epetra()
{
    delete mEpetraVector;

    delete mImporter;
    mImporter = nullptr;

    if ( mManageMap )
    {
        delete mMap;
    }
}

//-----------------------------------------------------------------------------

real& Vector_Epetra::operator()(
        sint aGlobalId,
        uint aVectorIndex )
{
    // Get offset for this vector
    uint tOffset = this->vec_local_length() * aVectorIndex;

    // Get local index
    uint tLocIndex = mMap->return_local_ind_of_global_Id( aGlobalId );

    // Return value
    return mValuesPtr[ tLocIndex + tOffset ];
}

//----------------------------------------------------------------------------------------------

void Vector_Epetra::replace_global_values(
        const moris::Matrix< DDSMat >& aGlobalIds,
        const moris::Matrix< DDRMat >& aValues,
        const uint&                    aVectorIndex )
{
    // check for empty vector
    if ( aGlobalIds.numel() == 0 )
    {
        return;
    }

    // check for valid IDs
    MORIS_ASSERT( aGlobalIds.min() >= 0 and aGlobalIds.max() < MORIS_SINT_MAX,
            "Vector_Epetra::replace_global_values - invalid ID range (%d, %d) provided",
            aGlobalIds.min(),
            aGlobalIds.max() );

    // call native epetra function
    int error = reinterpret_cast< Epetra_FEVector* >( mEpetraVector )->    //
                ReplaceGlobalValues(                                       //
                        aGlobalIds.numel(),
                        aGlobalIds.data(),
                        aValues.data(),
                        aVectorIndex );

    MORIS_ERROR( error == 0,
            "Vector_Epetra::replace_global_values - failed" );
}

//----------------------------------------------------------------------------------------------

void Vector_Epetra::replace_global_values(
        const Vector< sint >& aGlobalIds,
        const Vector< real >& aValues )
{
    // check for empty vector
    if ( aGlobalIds.size() == 0 )
    {
        return;
    }

    // call native epetra function
    int error = reinterpret_cast< Epetra_FEVector* >( mEpetraVector )->    //
                ReplaceGlobalValues(                                       //
                        aGlobalIds.size(),
                        aGlobalIds.memptr(),
                        aValues.memptr(),
                        0 );

    MORIS_ERROR( error == 0,
            "Vector_Epetra::replace_global_values - failed" );
}

//----------------------------------------------------------------------------------------------

void Vector_Epetra::sum_into_global_values(
        const moris::Matrix< DDSMat >& aGlobalIds,
        const moris::Matrix< DDRMat >& aValues,
        const uint&                    aVectorIndex )
{
    // check for empty vector
    if ( aGlobalIds.numel() == 0 )
    {
        return;
    }

    // check for valid IDs
    MORIS_ASSERT( aGlobalIds.min() >= 0 and aGlobalIds.max() < MORIS_SINT_MAX,
            "Vector_Epetra::sum_into_global_values - invalid ID range (%d, %d) provided",
            aGlobalIds.min(),
            aGlobalIds.max() );

    // call native epetra function
    if ( mVecBuildWithPointMap )
    {
        Matrix< IdMat > tPointFreeIds;
        mMap->translate_ids_to_free_point_ids( aGlobalIds, tPointFreeIds, false );

        // sum a number (aNumMyDofs) of values (mem_pointer( aRHSVal )) into given positions (mem_pointer( aElementTopology )) of the vector
        int error = reinterpret_cast< Epetra_FEVector* >( mEpetraVector )->    //
                    SumIntoGlobalValues(                                       //
                            tPointFreeIds.numel(),
                            tPointFreeIds.data(),
                            aValues.data(),
                            aVectorIndex );

        MORIS_ERROR( error == 0,
                "Vector_Epetra::sum_into_global_values - failed" );
    }
    else
    {
        // sum a number (aNumMyDofs) of values (mem_pointer( aRHSVal )) into given positions (mem_pointer( aElementTopology )) of the vector
        int error = reinterpret_cast< Epetra_FEVector* >( mEpetraVector )->    //
                    SumIntoGlobalValues(                                       //
                            aGlobalIds.numel(),
                            aGlobalIds.data(),
                            aValues.data(),
                            aVectorIndex );

        MORIS_ERROR( error == 0,
                "Vector_Epetra::sum_into_global_values - failed" );
    }
}

//----------------------------------------------------------------------------------------------

void Vector_Epetra::sum_into_global_values(
        const Vector< sint >&   aGlobalIds,
        const Matrix< DDRMat >& aValues,
        const uint&             aVectorIndex )
{
    // check for empty vector
    if ( aGlobalIds.size() == 0 )
    {
        return;
    }

    // call native epetra function
    if ( mVecBuildWithPointMap )
    {
        Vector< sint > tPointFreeIds;
        mMap->translate_ids_to_free_point_ids( aGlobalIds, tPointFreeIds, false );

        // sum a number (aNumMyDofs) of values (mem_pointer( aRHSVal )) into given positions (mem_pointer( aElementTopology )) of the vector
        int error = reinterpret_cast< Epetra_FEVector* >( mEpetraVector )->    //
                    SumIntoGlobalValues(                                       //
                            tPointFreeIds.size(),
                            tPointFreeIds.memptr(),
                            aValues.data(),
                            aVectorIndex );

        MORIS_ERROR( error == 0,
                "Vector_Epetra::sum_into_global_values - failed" );
    }
    else
    {
        // sum a number (aNumMyDofs) of values (mem_pointer( aRHSVal )) into given positions (mem_pointer( aElementTopology )) of the vector
        int error = reinterpret_cast< Epetra_FEVector* >( mEpetraVector )->    //
                    SumIntoGlobalValues(                                       //
                            aGlobalIds.size(),
                            aGlobalIds.memptr(),
                            aValues.data(),
                            aVectorIndex );

        MORIS_ERROR( error == 0,
                "Vector_Epetra::sum_into_global_values - failed" );
    }
}

//----------------------------------------------------------------------------------------------

void Vector_Epetra::vector_global_assembly()
{
    // Gather any overlapping/shared data into the non-overlapping partitioning defined by the Map.
    int error = reinterpret_cast< Epetra_FEVector* >( mEpetraVector )->GlobalAssemble();

    MORIS_ERROR( error == 0,
            "Vector_Epetra::vector_global_assembly - failed" );
}

//----------------------------------------------------------------------------------------------

void Vector_Epetra::vec_plus_vec(
        const moris::real& aScaleA,
        sol::Dist_Vector&  aVecA,
        const moris::real& aScaleThis )
{
    auto*      tSource        = dynamic_cast< Vector_Epetra* >( &aVecA );
    const bool tValid         = tSource != nullptr && mNumVectors == tSource->mNumVectors;
    sint       tLocalTransfer = 2;
    if ( tValid )
    {
        const auto& tTargetMap = *mMap->get_epetra_map();
        const auto& tSourceMap = *tSource->mMap->get_epetra_map();
        const int   tLocalSize = tTargetMap.NumMyElements();

        // Compare the local MORIS ID ordering. SameAs can enter a collective
        // only on ranks where the map data differ.
        const bool tSameLayout = tTargetMap.DataPtr() == tSourceMap.DataPtr()
                              || ( tLocalSize == tSourceMap.NumMyElements()
                                      && ( tLocalSize == 0
                                              || std::equal( tTargetMap.MyGlobalElements(),
                                                      tTargetMap.MyGlobalElements() + tLocalSize,
                                                      tSourceMap.MyGlobalElements() ) ) );
        tLocalTransfer = static_cast< sint >( !tSameLayout );
    }

    // Even ranks with matching local layouts must participate in a transfer.
    const sint tTransfer = max_all( tLocalTransfer );
    MORIS_ERROR( tTransfer < 2,
            "Vector_Epetra::vec_plus_vec - Epetra operands and matching RHS counts are required." );
    if ( tTransfer == 0 )
    {
        const int tError = mEpetraVector->Update( aScaleA, *tSource->mEpetraVector, aScaleThis );
        MORIS_ERROR( tError == 0, "Vector_Epetra::vec_plus_vec - Vector update failed." );
        return;
    }

    // Point maps use compact solver IDs. View the same local values in MORIS
    // ID order before importing, so reordered maps and all RHS columns agree.
    const auto&        tImporter = this->get_importer( *tSource );
    Epetra_MultiVector tSourceById( View, tImporter.SourceMap(), tSource->mEpetraVector->Pointers(), mNumVectors );
    Epetra_MultiVector tMappedValues( tImporter.TargetMap(), mNumVectors, true );

    const int tImportError = tMappedValues.Import( tSourceById, tImporter, Insert );
    MORIS_ERROR( tImportError == 0, "Vector_Epetra::vec_plus_vec - Map transfer failed." );
    const int tUpdateError = mEpetraVector->Update( aScaleA, tMappedValues, aScaleThis );
    MORIS_ERROR( tUpdateError == 0, "Vector_Epetra::vec_plus_vec - Vector update failed." );
}

//----------------------------------------------------------------------------------------------

void Vector_Epetra::add_vector(
        sol::Dist_Vector& aSourceVec,
        sol::Dist_Vector& aWorkspace )
{
    // Restrict all RHS columns using MORIS DOF IDs before adding in this vector's
    // point-map ordering. Direct addition of an all-field source to a subsystem
    // would use the wrong rows in vec_plus_vec's different-map fallback.
    aWorkspace.vec_put_scalar( 0.0 );

    aWorkspace.import_local_to_global( aSourceVec );

    this->vec_plus_vec( 1.0, aWorkspace, 1.0 );
}

//----------------------------------------------------------------------------------------------

void Vector_Epetra::scale_vector( const moris::real& aValue )
{
    MORIS_ERROR( mEpetraVector->Scale( aValue ) == 0, "Vector_Epetra::scale_vector - Scaling failed." );
}

//----------------------------------------------------------------------------------------------

void Vector_Epetra::scale_vector(
        const moris::real& aValue,
        const moris::uint& aVecIndex )
{
    MORIS_ERROR( aVecIndex < static_cast< moris::uint >( mNumVectors ), "Vector_Epetra::scale_vector - RHS column out of range." );
    double*    tValues = mEpetraVector->Pointers()[ aVecIndex ];
    const sint tLength = this->vec_local_length();
    for ( sint i = 0; i < tLength; ++i )
    {
        tValues[ i ] *= aValue;
    }
}

//----------------------------------------------------------------------------------------------

void Vector_Epetra::import_local_to_global( sol::Dist_Vector& aSourceVec )
{
    auto*      tSource = dynamic_cast< Vector_Epetra* >( &aSourceVec );
    const bool tValid  = tSource != nullptr && mNumVectors == tSource->mNumVectors;

    // SameAs can communicate for different map objects. Compare identities
    // locally, then take the same copy/reuse/rebuild path on every rank.
    const bool tDirectCopy = tValid && mMap->get_epetra_map()->DataPtr() == tSource->mMap->get_epetra_map()->DataPtr()
                          && mEpetraVector->Map().DataPtr() == tSource->mEpetraVector->Map().DataPtr();
    const sint tTransfer = max_all( tValid ? static_cast< sint >( !tDirectCopy ) : sint( 2 ) );
    MORIS_ERROR( tTransfer < 2,
            "Vector_Epetra::import_local_to_global - Epetra operands and matching RHS counts are required." );
    if ( tTransfer == 0 )
    {
        MORIS_ERROR( mEpetraVector->Update( 1.0, *tSource->mEpetraVector, 0.0 ) == 0,
                "Vector_Epetra::import_local_to_global - Vector copy failed." );
        return;
    }

    const auto& tImporter  = this->get_importer( *tSource );
    const auto& tTargetMap = tImporter.TargetMap();

    // Borrow source storage in the importer's application-ID order.
    Epetra_MultiVector tSourceById( View, tImporter.SourceMap(), tSource->mEpetraVector->Pointers(), mNumVectors );
    if ( mEpetraVector->Map().DataPtr() == tTargetMap.DataPtr() )
    {
        MORIS_ERROR( mEpetraVector->Import( tSourceById, tImporter, Insert ) == 0,
                "Vector_Epetra::import_local_to_global - Map transfer failed." );
        return;
    }

    // Compact point-map destinations also need an application-ID view.
    Epetra_MultiVector tTargetById( View, tTargetMap, mEpetraVector->Pointers(), mNumVectors );
    MORIS_ERROR( tTargetById.Import( tSourceById, tImporter, Insert ) == 0,
            "Vector_Epetra::import_local_to_global - Map transfer failed." );
}

//----------------------------------------------------------------------------------------------

const Epetra_Import& Vector_Epetra::get_importer( const Vector_Epetra& aSource )
{
    const auto& tSourceMap = *aSource.mMap->get_epetra_map();
    const auto& tTargetMap = *mMap->get_epetra_map();
    const bool  tRebuild   = !mImportSourceMap || mImportSourceMap->DataPtr() != tSourceMap.DataPtr();
    if ( max_all( static_cast< sint >( tRebuild ) ) != 0 )
    {
        // Use fresh directory and message-tag state on all ranks. The selected
        // source maps may have different histories of Epetra distributor calls.
        Communicator_Epetra tImportComm;
        Epetra_Map          tImportSource( -1, tSourceMap.NumMyElements(), tSourceMap.MyGlobalElements(), tSourceMap.IndexBase(), *tImportComm.get_epetra_comm() );
        auto                tImporter       = std::make_unique< Epetra_Import >( tTargetMap, tImportSource );
        auto                tSourceIdentity = std::make_unique< Epetra_BlockMap >( tSourceMap );
        delete mImporter;
        mImporter        = tImporter.release();
        mImportSourceMap = std::move( tSourceIdentity );
    }

    return *mImporter;
}

//----------------------------------------------------------------------------------------------

void Vector_Epetra::vec_put_scalar( const moris::real& aValue )
{
    // set all entries of this vector to aValue
    mEpetraVector->PutScalar( aValue );
}

//----------------------------------------------------------------------------------------------

void Vector_Epetra::random()
{
    // set all entries to random values
    mEpetraVector->Random();
}

//----------------------------------------------------------------------------------------------

moris::sint
Vector_Epetra::vec_local_length() const
{
    // get local length
    return (moris::sint)mEpetraVector->MyLength();
}

//----------------------------------------------------------------------------------------------

moris::sint
Vector_Epetra::vec_global_length() const
{
    // get global length of this vector
    return (moris::sint)mEpetraVector->GlobalLength();
}

//----------------------------------------------------------------------------------------------

Vector< moris::real >
Vector_Epetra::vec_norm2()
{
    Vector< moris::real > tNorm( mNumVectors, 0.0 );

    // get the norm2 of this vector
    mEpetraVector->Norm2( tNorm.data().data() );

    return tNorm;
}

//----------------------------------------------------------------------------------------------

void Vector_Epetra::extract_copy( moris::Matrix< DDRMat >& LHSValues )
{
    // std::cout<<*mEpetraVector<<std::endl;

    moris::sint tVectorLength = this->vec_local_length();

    LHSValues.set_size( tVectorLength, mNumVectors );

    // needed as offset parameter for Epetra. =tVectorLength
    sint tMyLDA = tVectorLength;

    // Get solution and output it in moris::Mat LHSValues
    mEpetraVector->ExtractCopy( LHSValues.data(), tMyLDA );
}

//----------------------------------------------------------------------------------------------

void Vector_Epetra::extract_copy( Vector< real >& aVector )
{
    moris::sint tVectorLength = this->vec_local_length();

    aVector.resize( tVectorLength );

    // needed as offset parameter for Epetra. =tVectorLength
    sint tMyLDA = tVectorLength;

    // Get solution and output it in moris::Mat LHSValues
    mEpetraVector->ExtractCopy( aVector.memptr(), tMyLDA );
}

//----------------------------------------------------------------------------------------------

void Vector_Epetra::extract_my_values(
        const moris::uint&                 aNumIndices,
        const moris::Matrix< DDSMat >&     aGlobalRows,
        const moris::uint&                 aRowOffsets,
        Vector< moris::Matrix< DDRMat > >& ExtractedValues )
{
    ExtractedValues.resize( mNumVectors );

    for ( moris::sint Ik = 0; Ik < mNumVectors; ++Ik )
    {
        ExtractedValues( Ik ).set_size( aNumIndices, 1 );
    }

    moris::sint tVecLength = this->vec_local_length();

    for ( moris::sint Ik = 0; Ik < mNumVectors; ++Ik )
    {
        moris::sint tOffset = tVecLength * Ik;

        for ( moris::uint Ii = 0; Ii < aNumIndices; ++Ii )
        {
            const int tLocIndex = mMap->return_local_ind_of_global_Id( aGlobalRows( Ii ) );

            MORIS_ASSERT( !( tLocIndex < 0 ), "Vector_Epetra::extract_my_values: local index < 0. this is not allowed" );

            ExtractedValues( Ik )( Ii ) = mValuesPtr[ tLocIndex + tOffset ];
        }
    }
}

//----------------------------------------------------------------------------------------------

void Vector_Epetra::print() const
{
    std::cout << *mEpetraVector << '\n';
}

//----------------------------------------------------------------------------------------------

void Vector_Epetra::save_vector_to_matrix_market_file( const char* aFilename )
{
    EpetraExt::MultiVectorToMatrixMarketFile( aFilename, *mEpetraVector );
}

//----------------------------------------------------------------------------------------------

void Vector_Epetra::save_vector_to_matlab_file( const char* aFilename )
{
    EpetraExt::MultiVectorToMatlabFile( aFilename, *mEpetraVector );
}

//----------------------------------------------------------------------------------------------

void Vector_Epetra::save_vector_to_HDF5( const char* aFilename )
{
    EpetraExt::HDF5 HDF5( mMap->get_epetra_map()->Comm() );
    HDF5.Create( aFilename );

    HDF5.Write( "map-" + std::to_string( mMap->get_epetra_map()->Comm().NumProc() ), *mMap->get_epetra_map() );
    HDF5.Write( "LHS", *mEpetraVector );

    HDF5.Close();
}

//-----------------------------------------------------------------------------

void Vector_Epetra::read_vector_from_HDF5(
        const char* aFilename,
        std::string aGroupName,
        sint        aVectorindex )
{
    // Note: the following function uses the existing map of the vector;
    //       thus the map of the vector read from hdf5 file needs to be consistent
    //       wit the map of the current vector

    // delete old Epetra Vector
    if ( mEpetraVector )
    {
        delete mEpetraVector;
    }

    // open hdf5 file
    Communicator_Epetra mEpetraComm;

    EpetraExt::HDF5 HDF5( *mEpetraComm.get_epetra_comm() );
    HDF5.Open( aFilename );

    // read new map
    Epetra_Map* tNewMap;

    HDF5.Read( "map-" + std::to_string( ( mEpetraComm.get_epetra_comm() )->NumProc() ), tNewMap );

    // read new multi-vector
    Epetra_MultiVector* tNewVector = nullptr;

    HDF5.Read( aGroupName, *tNewMap, tNewVector );

    // close hdf5 file
    HDF5.Close();

    // extract single vector from multi-vector
    if ( aVectorindex > 0 )
    {
        // get number of read vectors
        MORIS_ERROR( aVectorindex < tNewVector->NumVectors(),
                "Vector_Epetra::read_vector_from_HDF5 - requested vector does not exist" );

        // get length of vector
        moris::sint tVecLength = tNewVector->MyLength();

        // create new vector
        mEpetraVector = new Epetra_FEVector( *tNewMap, 1 );

        // start address in multi-vector
        real* tStart = tNewVector->Values() + tVecLength * aVectorindex;
        real* tEnd   = tStart + tVecLength - 1;

        // copy vector of requested index onto member vector
        std::copy( tStart, tEnd, mEpetraVector->Values() );
    }
    else
    {
        // set vector to vector read from file
        mEpetraVector = tNewVector;
    }

    // set member variables
    mNumVectors = mEpetraVector->NumVectors();
    mValuesPtr  = mEpetraVector->Values();

    // delete map read from hdf5 file
    delete tNewMap;
}

//----------------------------------------------------------------------------------------------

void Vector_Epetra::check_vector()
{
}
