/* *********************************************************
*
*   Project Name:        KratosStructuralApplication
*   Last Modified by:    $Author: janosch $
*   Date:                $Date: 2009-01-14 17:14:12 $
*
* ***********************************************************/

// System includes
#include <iostream>

// External includes
#include<cmath>

// Project includes

#include "utilities/math_utils.h"
#include "constitutive_laws/dummy_constitutive_law.h"
#include "structural_application_variables.h"

namespace Kratos
{


/**
 * TO BE TESTED!!!
 */
DummyConstitutiveLaw::DummyConstitutiveLaw()
    : ConstitutiveLaw()
{
}

/**
 * TO BE TESTED!!!
 */
DummyConstitutiveLaw::~DummyConstitutiveLaw()
{
}

bool DummyConstitutiveLaw::Has( const Variable<int>& rThisVariable ) const
{
    return false;
}

bool DummyConstitutiveLaw::Has( const Variable<double>& rThisVariable ) const
{
    return false;
}

bool DummyConstitutiveLaw::Has( const Variable<Vector>& rThisVariable ) const
{
    return false;
}

bool DummyConstitutiveLaw::Has( const Variable<Matrix>& rThisVariable ) const
{
    return false;
}

int& DummyConstitutiveLaw::GetValue( const Variable<int>& rThisVariable, int& rValue )
{
    if(rThisVariable == PARENT_ELEMENT_ID)
        rValue = mElemId;
    if(rThisVariable == INTEGRATION_POINT_INDEX)
        rValue = mGaussId;
    return rValue;
}

double& DummyConstitutiveLaw::GetValue( const Variable<double>& rThisVariable, double& rValue )
{
    rValue = 0.0;
    return rValue;
}

Vector& DummyConstitutiveLaw::GetValue( const Variable<Vector>& rThisVariable, Vector& rValue )
{
    rValue.clear();
    return rValue;
}

Matrix& DummyConstitutiveLaw::GetValue( const Variable<Matrix>& rThisVariable, Matrix& rValue )
{
    rValue.clear();
    return rValue;
}

void DummyConstitutiveLaw::SetValue( const Variable<int>& rThisVariable, const int& rValue,
                                     const ProcessInfo& rCurrentProcessInfo )
{
    if(rThisVariable == PARENT_ELEMENT_ID)
        mElemId = rValue;
    if(rThisVariable == INTEGRATION_POINT_INDEX)
        mGaussId = rValue;
}

void DummyConstitutiveLaw::SetValue( const Variable<double>& rThisVariable, const double& rValue,
                                     const ProcessInfo& rCurrentProcessInfo )
{
}

void DummyConstitutiveLaw::SetValue( const Variable<array_1d<double, 3> >& rThisVariable,
                                     const array_1d<double, 3>& rValue,
                                     const ProcessInfo& rCurrentProcessInfo )
{
}

void DummyConstitutiveLaw::SetValue( const Variable<Vector>& rThisVariable, const Vector& rValue,
                                     const ProcessInfo& rCurrentProcessInfo )
{
}

void DummyConstitutiveLaw::SetValue( const Variable<Matrix>& rThisVariable, const Matrix& rValue,
                                     const ProcessInfo& rCurrentProcessInfo )
{
}


void DummyConstitutiveLaw::InitializeMaterial( const Properties& props,
        const GeometryType& geom,
        const Vector& ShapeFunctionsValues )
{
}

void DummyConstitutiveLaw::ResetMaterial( const Properties& props,
        const GeometryType& geom,
        const Vector& ShapeFunctionsValues )
{
}

void DummyConstitutiveLaw::InitializeSolutionStep( const Properties& props,
        const GeometryType& geom, //this is just to give the array of nodes
        const Vector& ShapeFunctionsValues ,
        const ProcessInfo& CurrentProcessInfo )
{
    // KRATOS_ERROR << "Error calling DummyConstitutiveLaw::" << __FUNCTION__
    //    << ", Properties: " << props.Id()
    //    << ", Element: " << mElemId
    //    << ", Point: " << mGaussId;
}

void DummyConstitutiveLaw::InitializeNonLinearIteration(const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues,
        const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_ERROR << "Error calling DummyConstitutiveLaw::" << __FUNCTION__
        << ", Properties: " << rMaterialProperties.Id()
        << ", Element: " << mElemId
        << ", Point: " << mGaussId;
}

void DummyConstitutiveLaw::FinalizeNonLinearIteration(const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues,
        const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_ERROR << "Error calling DummyConstitutiveLaw::" << __FUNCTION__
        << ", Properties: " << rMaterialProperties.Id()
        << ", Element: " << mElemId
        << ", Point: " << mGaussId;
}

void DummyConstitutiveLaw::FinalizeSolutionStep( const Properties& props,
        const GeometryType& geom, //this is just to give the array of nodes
        const Vector& ShapeFunctionsValues ,
        const ProcessInfo& CurrentProcessInfo )
{
    // KRATOS_ERROR << "Error calling DummyConstitutiveLaw::" << __FUNCTION__
    //     << ", Properties: " << props.Id()
    //     << ", Element: " << mElemId
    //     << ", Point: " << mGaussId;
}

int DummyConstitutiveLaw::CalculateMaterialResponse( const Vector& StrainVector,
        const Matrix& DeformationGradient,
        Vector& StressVector,
        Matrix& AlgorithmicTangent,
        const ProcessInfo& CurrentProcessInfo,
        const Properties& props,
        const GeometryType& geom,
        const Vector& ShapeFunctionsValues,
        bool CalculateStresses,
        int CalculateTangent,
        bool SaveInternalVariables )
{
    KRATOS_ERROR << "Error calling DummyConstitutiveLaw::" << __FUNCTION__
        << ", Properties: " << props.Id()
        << ", Element: " << mElemId
        << ", Point: " << mGaussId;
    return -1;
}

//**********************************************************************
int DummyConstitutiveLaw::Check( const Properties& props, const GeometryType& geom, const ProcessInfo& CurrentProcessInfo ) const
{
    KRATOS_TRY

    return 0;

    KRATOS_CATCH( "" );
}

} // Namespace Kratos
