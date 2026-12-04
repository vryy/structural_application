/* *********************************************************
 *
*   Project Name:        KratosStructuralApplication
 *   Last Modified by:    $Author: hbui $
 *   Date:                $Date: 9 Nov 2015 $
 *
 * ***********************************************************/

#if !defined(KRATOS_CAM_CLAY_3D_H_INCLUDED )
#define  KRATOS_CAM_CLAY_3D_H_INCLUDED

// System includes

// External includes

// Project includes
#include "includes/constitutive_law.h"
//#include "custom_utilities/yield_plot_utility.h"

//#define ENABLE_YIELD_PLOT

namespace Kratos
{

/**
 * Defines a cam-clay constitutive law in 3D space.
 * REF: + Msc thesis, Enes Siljak, Bochum, 2010
 *      + Borja et al, Cam-Clay plasticity, Part 1: Implicit integration of elasto-plastic constitutive relations
 */

class CamClay3D : public ConstitutiveLaw
{
public:
    /**
     * Type Definitions
     */
    typedef ConstitutiveLaw BaseType;

    #ifdef BOOST_NO_CXX11_CONSTEXPR
    const static double TOL;
    #else
//    constexpr static double TOL = 1.0e-5;
    constexpr static double TOL = 1.0e-8;
    #endif

    const static double unit4thSym3D[][6];

    static const double unit2nd3D[6];

    /**
     * Counted pointer of CamClay3D
     */
    KRATOS_CLASS_POINTER_DEFINITION(CamClay3D);

    /**
     * Life Cycle
     */
    /**
     * Default constructor.
     */
    CamClay3D();

    ConstitutiveLaw::Pointer Clone() const override
    {
        ConstitutiveLaw::Pointer p_clone( new CamClay3D() );
        return p_clone;
    }

    /**
     * Destructor.
     */
    ~CamClay3D() override;

    /**
     * Operators
     */
    /**
     * Operations
     */
    bool Has( const Variable<int>& rThisVariable ) const override;
    bool Has( const Variable<double>& rThisVariable ) const override;
    bool Has( const Variable<Vector>& rThisVariable ) const override;
    bool Has( const Variable<Matrix>& rThisVariable ) const override;

    int& GetValue( const Variable<int>& rThisVariable, int& rValue ) override;
    double& GetValue( const Variable<double>& rThisVariable, double& rValue ) override;
    Vector& GetValue( const Variable<Vector>& rThisVariable, Vector& rValue ) override;
    Matrix& GetValue( const Variable<Matrix>& rThisVariable, Matrix& rValue ) override;

    void SetValue( const Variable<int>& rThisVariable, const int& rValue,
                   const ProcessInfo& rCurrentProcessInfo ) override;
    void SetValue( const Variable<double>& rThisVariable, const double& rValue,
                   const ProcessInfo& rCurrentProcessInfo ) override;
    void SetValue( const Variable<Vector>& rThisVariable, const Vector& rValue,
                   const ProcessInfo& rCurrentProcessInfo ) override;
    void SetValue( const Variable<Matrix>& rThisVariable, const Matrix& rValue,
                   const ProcessInfo& rCurrentProcessInfo ) override;

    /**
     * Material parameters are inizialized
     */
    void InitializeMaterial( const Properties& props,
                             const GeometryType& geom,
                             const Vector& ShapeFunctionsValues ) override;

    /**
     * As this constitutive law describes only linear elastic material properties
     * this function is rather useless and in fact does nothing
     */
    void InitializeSolutionStep( const Properties& props,
                                 const GeometryType& geom, //this is just to give the array of nodes
                                 const Vector& ShapeFunctionsValues,
                                 const ProcessInfo& CurrentProcessInfo ) override;

    void InitializeNonLinearIteration( const Properties& props,
                                       const GeometryType& geom, //this is just to give the array of nodes
                                       const Vector& ShapeFunctionsValues,
                                       const ProcessInfo& CurrentProcessInfo ) override;

    void ResetMaterial( const Properties& props,
                        const GeometryType& geom,
                        const Vector& ShapeFunctionsValues ) override;

    void FinalizeNonLinearIteration( const Properties& props,
                                     const GeometryType& geom, //this is just to give the array of nodes
                                     const Vector& ShapeFunctionsValues,
                                     const ProcessInfo& CurrentProcessInfo ) override;

    void FinalizeSolutionStep( const Properties& props,
                               const GeometryType& geom, //this is just to give the array of nodes
                               const Vector& ShapeFunctionsValues,
                               const ProcessInfo& CurrentProcessInfo ) override;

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
               const ProcessInfo& CurrentProcessInfo ) const override;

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
     * returns the size of the strain vector of the current constitutive law
     * NOTE: this function HAS TO BE IMPLEMENTED by any derived class
     */
    SizeType GetStrainSize() const final
    {
        return 6;
    }

private:

    ///@name Serialization
    ///@{

    friend class Serializer;

    void save( Serializer& rSerializer ) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS( rSerializer, ConstitutiveLaw );
        rSerializer.save( "CurrentStress", mCurrentStress );
        rSerializer.save( "LastStress", mLastStress );
        rSerializer.save( "NU", mNU );
    }

    void load( Serializer& rSerializer ) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS( rSerializer, ConstitutiveLaw );
        rSerializer.load( "CurrentStress", mCurrentStress );
        rSerializer.load( "LastStress", mLastStress );
        rSerializer.load( "NU", mNU );
    }

    ///@}

    /**
     * Member Variables
     */

    Vector mPrestress;
    Vector mCurrentStress;
    Vector mLastStress;
    Vector mCurrentStrain;
    Vector mLastStrain;
    Vector mLastStrainIncr;
    double mKm, mGm, mNU;
    double mM, mLambda, mKappa, mVoidRatio, mPc, mTheta, mPk, mQk, mPck, mDGamma;

    std::size_t mParentElementId;
    std::size_t mIntegrationPointIndex;

    bool mIsYielded;

    #ifdef ENABLE_YIELD_PLOT
    YieldPlotUtility::Pointer mPlotUtil;
    #endif

    /**
     * Un accessible methods
     */
    int returnMapping(double pTr, double qTr);
    int calculateF(std::vector<double>& rResults, double pTr, double qTr);
    void getFactors(Vector& rResults, double devS);
    int solveG(double& Pc, double pTr);
    double getP();

    void CalculateElasticTangent(Matrix& C, double K, double G);
    Vector& getDeviatoricComp(Vector& devStress, const Vector& stress);
    double getJ2(const Vector& devStress);

    void StressIntegration(const Vector& StrainVector, Vector& StressVector);
    void ComputeTangent(Matrix& AlgorithmicTangent);

    /**
     * Assignment operator.
     */
    //CamClay3D& operator=(const IsotropicPlaneStressWrinklingNew& rOther);
    /**
     * Copy constructor.
     */
    //CamClay3D(const IsotropicPlaneStressWrinklingNew& rOther);
}; // Class CamClay3D

} // namespace Kratos.

#undef ENABLE_YIELD_PLOT

#endif // KRATOS_CAM_CLAY_3D_H_INCLUDED defined
