/* *********************************************************
 *
 *   Project Name:        KratosStructuralApplication
 *   Last Modified by:    $Author: hbui $
 *   Date:                $Date: 2013-05-22 17:18:00 $
 *
 * ***********************************************************/

#if !defined(KRATOS_PLANE_STRESS_H_INCLUDED )
#define  KRATOS_PLANE_STRESS_H_INCLUDED

// System includes

// External includes

// Project includes
#include "includes/constitutive_law.h"


namespace Kratos
{

/**
 * Defines a linear elastic isotropic constitutive law in 3D space.
 * This material law is defined by the parameters E (Young's modulus)
 * and NU (Poisson ratio)
 * As there are no further parameters the functionality is limited
 * to linear elasticity.
 */
class PlaneStress : public ConstitutiveLaw
{
public:
    /**
     * Type Definitions
     */
    typedef ConstitutiveLaw BaseType;
    typedef BaseType::SizeType SizeType;

    /**
     * Counted pointer of PlaneStress
     */
    KRATOS_CLASS_POINTER_DEFINITION( PlaneStress );

    /**
     * Life Cycle
     */
    /**
     * Default constructor.
     */
    PlaneStress();

    /**
     * Destructor.
     */
    ~PlaneStress() override;

    /**
     * Operators
     */

    /**
     * Operations
     */

    BaseType::Pointer Clone() const final
    {
        BaseType::Pointer p_clone(new PlaneStress());
        return p_clone;
    }

    ConstitutiveLaw::StrainMeasure GetStrainMeasure() const final
    {
        return StrainMeasure_Infinitesimal;
    }

    ConstitutiveLaw::StressMeasure GetStressMeasure() const final
    {
        return StressMeasure_Cauchy;
    }

    void GetLawFeatures(Features& rFeatures) const final
    {
        rFeatures.SetStrainMeasure(this->GetStrainMeasure());
    }

    SizeType GetStrainSize() const final;

    bool Has(const Variable<int>& rThisVariable) const override;
    bool Has(const Variable<double>& rThisVariable) const override;
    bool Has(const Variable<Vector>& rThisVariable) const override;
    bool Has(const Variable<Matrix>& rThisVariable) const override;

    void SetValue(const Variable<int>& rVariable,
                  const int& Value,
                  const ProcessInfo& rCurrentProcessInfo) override;
    void SetValue(const Variable<double>& rVariable,
                  const double& Value,
                  const ProcessInfo& rCurrentProcessInfo) override;
    void SetValue(const Variable<Vector>& rThisVariable,
                  const Vector& rValue,
                  const ProcessInfo& rCurrentProcessInfo) override;
    void SetValue(const Variable<Matrix>& rThisVariable,
                  const Matrix& rValue,
                  const ProcessInfo& rCurrentProcessInfo) override;

    int& GetValue(const Variable<int>& rThisVariable, int& rValue) override;
    double& GetValue(const Variable<double>& rThisVariable, double& rValue) override;
    Vector& GetValue(const Variable<Vector>& rThisVariable, Vector& rValue) override;

    /**
     * Material parameters are inizialized
     */
    void InitializeMaterial(const Properties& props,
                            const GeometryType& geom,
                            const Vector& ShapeFunctionsValues) override;

    void ResetMaterial( const Properties& props,
                        const GeometryType& geom,
                        const Vector& ShapeFunctionsValues ) override;

    void RewindMaterial( const Properties& rMaterialProperties,
                         const GeometryType& rElementGeometry,
                         const Vector& rShapeFunctionsValues ) final;

    /**
     * Calculates the constitutive matrix for a given strain vector
     * @param StrainVector the current vector of strains the constitutive
     * matrix is to be generated for
     * @param rResult Matrix the result will be stored in
     */
    void CalculateConstitutiveMatrix(Matrix& rResult) const;

    /**
     * Calculates the stresses for given strain state
     * @param StrainVector the current vector of strains
     * @param rResult the stress vector corresponding to the given strains
     */
    void CalculateStress(const Vector& StrainVector, Vector& rResult);

    void InitializeNonLinearIteration( const Properties& rMaterialProperties,
            const GeometryType& rElementGeometry,
            const Vector& rShapeFunctionsValues,
            const ProcessInfo& rCurrentProcessInfo ) override;

    void FinalizeNonLinearIteration( const Properties& rMaterialProperties,
            const GeometryType& rElementGeometry,
            const Vector& rShapeFunctionsValues,
            const ProcessInfo& rCurrentProcessInfo ) override;

    /**
     * Calculates the cauchy stresses. For a given deformation and stress state
     * the cauchy stress vector is calculated
     * @param Cauchy_StressVector the result vector of cauchy stresses (will be overwritten)
     * @param F the current deformation gradient
     * @param PK2_StressVector the current second Piola-Kirchhoff-Stress vector
     * @param GreenLagrangeStrainVector the current Green-Lagrangian strains
     */
    void CalculateCauchyStresses( Vector& Cauchy_StressVector,
                                  const Matrix& F,
                                  const Vector& PK2_StressVector,
                                  const Vector& GreenLagrangeStrainVector ) const;

    /**
     * converts a strain vector styled variable into its form, which the
     * deviatoric parts are no longer multiplied by 2
     */
    void Calculate( const Variable<Matrix >& rVariable,
                    Matrix& rResult,
                    const ProcessInfo& rCurrentProcessInfo) const;

    void Calculate( const Variable<double>& rVariable,
                    double& Output,
                    const ProcessInfo& rCurrentProcessInfo ) const;

    /**
     * Computes the material response in terms of Cauchy stresses and constitutive tensor
     * @see Parameters
     */
    void CalculateMaterialResponseCauchy( Parameters& rValues ) final;

    int CalculateMaterialResponse( const Vector& StrainVector,
                                   const Matrix& DeformationGradient,
                                   Vector& StressVector,
                                   Matrix& AlgorithmicTangent,
                                   const ProcessInfo& CurrentProcessInfo,
                                   const Properties& props,
                                   const GeometryType& geom,
                                   const Vector& ShapeFunctionsValues,
                                   bool CalculateStresses = true,
                                   int CalculateTangent = true,
                                   bool SaveInternalVariables = true
                                 ) override;

    /**
     * Input and output
     */

    /**
     * Turn back information as a string.
     */
    std::string Info() const final
    {
        return "PlaneStress";
    }

    /**
     * Print information about this object.
     */
    void PrintInfo(std::ostream& rOStream) const final
    {
        rOStream << Info();
    }

    int Check( const Properties& props,
               const GeometryType& geom,
               const ProcessInfo& CurrentProcessInfo ) const final;

private:

    ///@name Serialization
    ///@{

    friend class Serializer;

    void save( Serializer& rSerializer ) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS( rSerializer, BaseType );
        rSerializer.save( "E", mE );
        rSerializer.save( "NU", mNU );
        rSerializer.save( "CurrentStress", mCurrentStress );
    }

    void load( Serializer& rSerializer ) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS( rSerializer, BaseType );
        rSerializer.load( "E", mE );
        rSerializer.load( "NU", mNU );
        rSerializer.load( "CurrentStress", mCurrentStress );
    }

    ///@}

    /**
     * calculates the linear elastic constitutive matrix in terms of Young's modulus and
     * Poisson ratio
     * @param E the Young's modulus
     * @param NU the Poisson ratio
     * @return the linear elastic constitutive matrix
     */
    void CalculateElasticMatrix(Matrix& C, const double E, const double NU) const;

    double mE, mNU;

    Vector mCurrentStress;

    double mPrestressFactor;
    Vector mPreStress;

    /**
     * Un accessible methods
     */
    /**
     * Assignment operator.
     */
    //PlaneStress& operator=(const ConstitutiveLaw& rOther);
    /**
     * Copy constructor.
     */
    //PlaneStress(const ConstitutiveLaw& rOther);
}; // Class PlaneStress

} // namespace Kratos.

#endif // KRATOS_PLANE_STRESS_H_INCLUDED  defined
