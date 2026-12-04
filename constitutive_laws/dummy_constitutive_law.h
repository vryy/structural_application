/* *********************************************************
 *
 *   Project Name:        KratosStructuralApplication
 *   Last Modified by:    $Author: janosch $
 *   Date:                $Date: 2008-01-25 08:37:31 $
 *
 * ***********************************************************/

#if !defined(KRATOS_STRUCTURAL_APPLICATION_DUMMY_CONSTITUTIVE_LAW_H_INCLUDED )
#define  KRATOS_STRUCTURAL_APPLICATION_DUMMY_CONSTITUTIVE_LAW_H_INCLUDED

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
class KRATOS_API(STRUCTURAL_APPLICATION) DummyConstitutiveLaw : public ConstitutiveLaw
{
public:
    /**
     * Type Definitions
     */
    typedef ConstitutiveLaw BaseType;
    /**
     * Counted pointer of DummyConstitutiveLaw
     */
    KRATOS_CLASS_POINTER_DEFINITION(DummyConstitutiveLaw);

    /**
     * Life Cycle
     */
    /**
     * Default constructor.
     */
    DummyConstitutiveLaw();

    ConstitutiveLaw::Pointer Clone() const final
    {
        ConstitutiveLaw::Pointer p_clone( new DummyConstitutiveLaw() );
        return p_clone;
    }

    /**
     * Destructor.
     */
    ~DummyConstitutiveLaw() override;

    /**
     * Operators
     */

    /**
     * Operations
     */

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
        rFeatures.SetStrainMeasure(ConstitutiveLaw::StrainMeasure_Infinitesimal);
    }

    bool Has( const Variable<int>& rThisVariable ) const final;
    bool Has( const Variable<double>& rThisVariable ) const final;
    bool Has( const Variable<Vector>& rThisVariable ) const final;
    bool Has( const Variable<Matrix>& rThisVariable ) const final;

    int& GetValue( const Variable<int>& rThisVariable, int& rValue ) final;
    double& GetValue( const Variable<double>& rThisVariable, double& rValue ) final;
    Vector& GetValue( const Variable<Vector>& rThisVariable, Vector& rValue ) final;
    Matrix& GetValue( const Variable<Matrix>& rThisVariable, Matrix& rValue ) final;

    void SetValue( const Variable<int>& rThisVariable, const int& rValue,
                   const ProcessInfo& rCurrentProcessInfo ) final;
    void SetValue( const Variable<double>& rThisVariable, const double& rValue,
                   const ProcessInfo& rCurrentProcessInfo ) final;
    void SetValue( const Variable<array_1d<double, 3 > >& rThisVariable,
                   const array_1d<double, 3 > & rValue, const ProcessInfo& rCurrentProcessInfo ) final;
    void SetValue( const Variable<Vector>& rThisVariable, const Vector& rValue,
                   const ProcessInfo& rCurrentProcessInfo ) final;
    void SetValue( const Variable<Matrix>& rThisVariable, const Matrix& rValue,
                   const ProcessInfo& rCurrentProcessInfo ) final;

    /**
     * Material parameters are inizialized
     */
    void InitializeMaterial( const Properties& props,
                             const GeometryType& geom,
                             const Vector& ShapeFunctionsValues ) final;

    void ResetMaterial( const Properties& props,
                        const GeometryType& geom,
                        const Vector& ShapeFunctionsValues ) final;

    void InitializeNonLinearIteration( const Properties& rMaterialProperties,
                                       const GeometryType& rElementGeometry,
                                       const Vector& rShapeFunctionsValues,
                                       const ProcessInfo& rCurrentProcessInfo) final;

    /**
     * As this constitutive law describes only linear elastic material properties
     * this function is rather useless and in fact does nothing
     */
    void InitializeSolutionStep( const Properties& props,
                                 const GeometryType& geom, //this is just to give the array of nodes
                                 const Vector& ShapeFunctionsValues,
                                 const ProcessInfo& CurrentProcessInfo ) final;

    void FinalizeNonLinearIteration( const Properties& rMaterialProperties,
                                     const GeometryType& rElementGeometry,
                                     const Vector& rShapeFunctionsValues,
                                     const ProcessInfo& rCurrentProcessInfo) final;

    void FinalizeSolutionStep( const Properties& props,
                               const GeometryType& geom, //this is just to give the array of nodes
                               const Vector& ShapeFunctionsValues,
                               const ProcessInfo& CurrentProcessInfo ) final;


    /**
     * This function is designed to be called once to perform all the checks needed
     * on the input provided. Checks can be "expensive" as the function is designed
     * to catch user's errors.
     * @param props
     * @param geom
     * @param CurrentProcessInfo
     * @return
     */
    int Check( const Properties& props,
               const GeometryType& geom,
               const ProcessInfo& CurrentProcessInfo ) const final;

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
                                 ) final;

    /**
     * returns the size of the strain vector of the current constitutive law
     * NOTE: this function HAS TO BE IMPLEMENTED by any derived class
     */
    SizeType GetStrainSize() const final
    {
        return 6;
    }

    /**
     * Input and output
     */

    /**
     * Turn back information as a string.
     */
    std::string Info() const final
    {
        return "DummyConstitutiveLaw";
    }

    /**
     * Print information about this object.
     */
    void PrintInfo(std::ostream& rOStream) const final
    {
        rOStream << Info();
    }

    /**
     * Print object's data.
     */
    void PrintData(std::ostream& rOStream) const final
    {
        rOStream << "ElemId: " << mElemId << ", GaussId: " << mGaussId << std::endl;
    }

private:

    int mElemId, mGaussId;

    ///@name Serialization
    ///@{

    friend class Serializer;

    void save( Serializer& rSerializer ) const final
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS( rSerializer, ConstitutiveLaw );
    }

    void load( Serializer& rSerializer ) final
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS( rSerializer, ConstitutiveLaw );
    }

    ///@}

}; // Class DummyConstitutiveLaw

} // namespace Kratos.

#endif // KRATOS_STRUCTURAL_APPLICATION_DUMMY_CONSTITUTIVE_LAW_H_INCLUDED  defined
