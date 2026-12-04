/* *********************************************************
*
*   Project Name:        KratosStructuralApplication
*   Last Modified by:    $Author: hbui $
*   Date:                $Date: 17/11/2023 $
*
* ***********************************************************/

#if !defined(KRATOS_STRUCTURAL_APPLICATION_ST_VENANT_KIRCHHOFF_H_INCLUDED )
#define  KRATOS_STRUCTURAL_APPLICATION_ST_VENANT_KIRCHHOFF_H_INCLUDED

// System includes

// External includes

// Project includes
#include "constitutive_laws/plane_strain.h"
#include "constitutive_laws/isotropic_3d.h"
#include "custom_utilities/sd_math_utils.h"


namespace Kratos
{

template<int TDim>
class StVenantKirchhoff;

template<>
class StVenantKirchhoff<2> : public PlaneStrain
{
    typedef PlaneStrain BaseType;

    ConstitutiveLaw::Pointer Clone() const override
    {
        ConstitutiveLaw::Pointer p_clone(new StVenantKirchhoff<2>());
        return p_clone;
    }

    ConstitutiveLaw::StrainMeasure GetStrainMeasure() const override
    {
        return StrainMeasure_GreenLagrange;
    }

    ConstitutiveLaw::StressMeasure GetStressMeasure() const override
    {
        return StressMeasure_PK2;
    }

    Matrix& GetValue( const Variable<Matrix>& rThisVariable, Matrix& rValue ) override
    {
        if( rThisVariable == PK2_STRESS_TENSOR )
        {
            if (rValue.size1() != 3 || rValue.size2() != 3)
                rValue.resize(3, 3, false);
            SD_MathUtils<double>::StressVectorToTensor(mCurrentStress, rValue);
        }

        return BaseType::GetValue(rThisVariable, rValue);
    }

    /**
     * Computes the material response in terms of 2nd Piola-Kirchhoff stresses and constitutive tensor
     * @see Parameters
     */
    void CalculateMaterialResponsePK2(Parameters& rValues) final
    {
        this->CalculateMaterialResponseCauchy(rValues);
    }

    std::string Info() const override
    {
        return "StVenantKirchhoff_PlaneStrain";
    }
};

template<>
class StVenantKirchhoff<3> : public Isotropic3D
{
    typedef Isotropic3D BaseType;

    ConstitutiveLaw::Pointer Clone() const override
    {
        ConstitutiveLaw::Pointer p_clone(new StVenantKirchhoff<3>());
        return p_clone;
    }

    ConstitutiveLaw::StrainMeasure GetStrainMeasure() const override
    {
        return StrainMeasure_GreenLagrange;
    }

    ConstitutiveLaw::StressMeasure GetStressMeasure() const override
    {
        return StressMeasure_PK2;
    }

    Matrix& GetValue( const Variable<Matrix>& rThisVariable, Matrix& rValue ) override
    {
        if( rThisVariable == PK2_STRESS_TENSOR )
        {
            if (rValue.size1() != 3 || rValue.size2() != 3)
                rValue.resize(3, 3, false);
            SD_MathUtils<double>::StressVectorToTensor(mCurrentStress, rValue);
        }

        return BaseType::GetValue(rThisVariable, rValue);
    }

    /**
     * Computes the material response in terms of 2nd Piola-Kirchhoff stresses and constitutive tensor
     * @see Parameters
     */
    void CalculateMaterialResponsePK2(Parameters& rValues) final
    {
        this->CalculateMaterialResponseCauchy(rValues);
    }

    std::string Info() const override
    {
        return "StVenantKirchhoff_3D";
    }
};

}  // namespace Kratos.

#endif // KRATOS_STRUCTURAL_APPLICATION_ST_VENANT_KIRCHHOFF_H_INCLUDED  defined
