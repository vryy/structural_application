/* *********************************************************
*
*   Project Name:        KratosStructuralApplication
*   Last Modified by:    $Author: hbui $
*   Date:                $Date: 5 Mar 2020 $
*
* ***********************************************************/

// System includes
#include <iostream>

// External includes
#include<cmath>

// Project includes
#include "utilities/math_utils.h"
#include "constitutive_laws/values_container_constitutive_law.h"
#include "structural_application_variables.h"

namespace Kratos
{

ValuesContainerConstitutiveLaw::ValuesContainerConstitutiveLaw()
: ConstitutiveLaw(), mpConstitutiveLaw(new ConstitutiveLaw())
{
}

ValuesContainerConstitutiveLaw::ValuesContainerConstitutiveLaw(ConstitutiveLaw::Pointer pOther)
: mpConstitutiveLaw(pOther)
{
}

/**
 * TO BE TESTED!!!
 */
ValuesContainerConstitutiveLaw::~ValuesContainerConstitutiveLaw()
{
}

bool ValuesContainerConstitutiveLaw::Has( const Variable<int>& rThisVariable ) const
{
    if (mValuesPosition.find(rThisVariable.Key()) != mValuesPosition.end())
        return true;

    return mpConstitutiveLaw->Has( rThisVariable );
}

bool ValuesContainerConstitutiveLaw::Has( const Variable<double>& rThisVariable ) const
{
    if (mValuesPosition.find(rThisVariable.Key()) != mValuesPosition.end())
        return true;

    return mpConstitutiveLaw->Has( rThisVariable );
}

bool ValuesContainerConstitutiveLaw::Has( const Variable<array_1d<double, 3> >& rThisVariable ) const
{
    if (mValuesPosition.find(rThisVariable.Key()) != mValuesPosition.end())
        return true;

    return mpConstitutiveLaw->Has( rThisVariable );
}

bool ValuesContainerConstitutiveLaw::Has( const Variable<Vector>& rThisVariable ) const
{
    if (mValuesPosition.find(rThisVariable.Key()) != mValuesPosition.end())
        return true;

    return mpConstitutiveLaw->Has( rThisVariable );
}

bool ValuesContainerConstitutiveLaw::Has( const Variable<Matrix>& rThisVariable ) const
{
    if (mValuesPosition.find(rThisVariable.Key()) != mValuesPosition.end())
        return true;

    return mpConstitutiveLaw->Has( rThisVariable );
}

int& ValuesContainerConstitutiveLaw::GetValue( const Variable<int>& rThisVariable, int& rValue )
{
    ValuesKeyMapType::iterator it = mValuesPosition.find(rThisVariable.Key());
    if (it != mValuesPosition.end())
    {
        rValue = mIntValues[it->second];
        return rValue;
    }

    return mpConstitutiveLaw->GetValue( rThisVariable, rValue );
}

double& ValuesContainerConstitutiveLaw::GetValue( const Variable<double>& rThisVariable, double& rValue )
{
    ValuesKeyMapType::iterator it = mValuesPosition.find(rThisVariable.Key());
    if (it != mValuesPosition.end())
    {
        rValue = mDoubleValues[it->second];
        return rValue;
    }

    return mpConstitutiveLaw->GetValue( rThisVariable, rValue );
}

array_1d<double, 3>& ValuesContainerConstitutiveLaw::GetValue( const Variable<array_1d<double, 3> >& rThisVariable, array_1d<double, 3>& rValue )
{
    return mpConstitutiveLaw->GetValue( rThisVariable, rValue );
}

Vector& ValuesContainerConstitutiveLaw::GetValue( const Variable<Vector>& rThisVariable, Vector& rValue )
{
    return mpConstitutiveLaw->GetValue( rThisVariable, rValue );
}

Matrix& ValuesContainerConstitutiveLaw::GetValue( const Variable<Matrix>& rThisVariable, Matrix& rValue )
{
    return mpConstitutiveLaw->GetValue( rThisVariable, rValue );
}

void ValuesContainerConstitutiveLaw::SetValue( const Variable<int>& rThisVariable, const int& rValue,
                            const ProcessInfo& rCurrentProcessInfo )
{
    mpConstitutiveLaw->SetValue( rThisVariable, rValue, rCurrentProcessInfo );
}

void ValuesContainerConstitutiveLaw::SetValue( const Variable<double>& rThisVariable, const double& rValue,
                            const ProcessInfo& rCurrentProcessInfo )
{
    ValuesKeyMapType::iterator it = mValuesPosition.find(rThisVariable.Key());
    if (it == mValuesPosition.end())
    {
        mDoubleValues.push_back(rValue);
        mValuesPosition[rThisVariable.Key()] = mDoubleValues.size()-1;
    }
    else
    {
        mDoubleValues[it->second] = rValue;
    }

    mpConstitutiveLaw->SetValue( rThisVariable, rValue, rCurrentProcessInfo );
}

void ValuesContainerConstitutiveLaw::SetValue( const Variable<array_1d<double, 3> >& rThisVariable,
                            const array_1d<double, 3>& rValue,
                            const ProcessInfo& rCurrentProcessInfo )
{
    mpConstitutiveLaw->SetValue( rThisVariable, rValue, rCurrentProcessInfo );
}

void ValuesContainerConstitutiveLaw::SetValue( const Variable<Vector>& rThisVariable, const Vector& rValue,
                            const ProcessInfo& rCurrentProcessInfo )
{
    mpConstitutiveLaw->SetValue( rThisVariable, rValue, rCurrentProcessInfo );
}

void ValuesContainerConstitutiveLaw::SetValue( const Variable<Matrix>& rThisVariable, const Matrix& rValue,
                            const ProcessInfo& rCurrentProcessInfo )
{
    mpConstitutiveLaw->SetValue( rThisVariable, rValue, rCurrentProcessInfo );
}

void ValuesContainerConstitutiveLaw::InitializeMaterial( const Properties& props,
                                      const GeometryType& geom,
                                      const Vector& ShapeFunctionsValues )
{
    mpConstitutiveLaw->InitializeMaterial( props, geom, ShapeFunctionsValues );
}

void ValuesContainerConstitutiveLaw::ResetMaterial( const Properties& props,
                                 const GeometryType& geom,
                                 const Vector& ShapeFunctionsValues )
{
    mpConstitutiveLaw->ResetMaterial( props, geom, ShapeFunctionsValues );
}

void ValuesContainerConstitutiveLaw::InitializeSolutionStep( const Properties& props,
        const GeometryType& geom, //this is just to give the array of nodes
        const Vector& ShapeFunctionsValues ,
        const ProcessInfo& CurrentProcessInfo )
{
    mpConstitutiveLaw->InitializeSolutionStep( props, geom, ShapeFunctionsValues, CurrentProcessInfo );
}

void ValuesContainerConstitutiveLaw::InitializeNonLinearIteration( const Properties& props,
        const GeometryType& geom, //this is just to give the array of nodes
        const Vector& ShapeFunctionsValues ,
        const ProcessInfo& CurrentProcessInfo )
{
    mpConstitutiveLaw->InitializeNonLinearIteration( props, geom, ShapeFunctionsValues, CurrentProcessInfo );
}

void ValuesContainerConstitutiveLaw::FinalizeNonLinearIteration( const Properties& props,
        const GeometryType& geom, //this is just to give the array of nodes
        const Vector& ShapeFunctionsValues ,
        const ProcessInfo& CurrentProcessInfo )
{
    mpConstitutiveLaw->FinalizeNonLinearIteration( props, geom, ShapeFunctionsValues, CurrentProcessInfo );
}

void ValuesContainerConstitutiveLaw::FinalizeSolutionStep( const Properties& props,
        const GeometryType& geom, //this is just to give the array of nodes
        const Vector& ShapeFunctionsValues ,
        const ProcessInfo& CurrentProcessInfo )
{
    mpConstitutiveLaw->FinalizeSolutionStep( props, geom, ShapeFunctionsValues, CurrentProcessInfo );
}

void ValuesContainerConstitutiveLaw::CalculateMaterialResponseCauchy(typename BaseType::Parameters& rValues)
{
    mpConstitutiveLaw->CalculateMaterialResponseCauchy(rValues);
}

//**********************************************************************
int ValuesContainerConstitutiveLaw::Check( const Properties& props, const GeometryType& geom, const ProcessInfo& CurrentProcessInfo ) const
{
    return mpConstitutiveLaw->Check(props, geom, CurrentProcessInfo);
}

} // Namespace Kratos
