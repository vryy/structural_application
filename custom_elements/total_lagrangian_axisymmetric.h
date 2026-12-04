//
//   Project Name:        KratosStructuralApplication
//   Modified by:         $Author: hbui $
//   Date:                $Date: 21 Nov 2023 $
//
//

#if !defined(KRATOS_TOTAL_LAGRANGIAN_AXISYMMETRIC_INCLUDED )
#define  KRATOS_TOTAL_LAGRANGIAN_AXISYMMETRIC_INCLUDED

// System includes

// External includes

// Project includes
#include "custom_elements/total_lagrangian.h"


namespace Kratos
{

///@name Kratos Globals
///@{

///@}
///@name Type Definitions
///@{

///@}
///@name  Enum's
///@{

///@}
///@name  Functions
///@{

///@}
///@name Kratos Classes
///@{

/// Short class definition.
/** Detail class definition.
 * Extend the total lagrangian element for Axisymmetric problem
 * Reference:
 * +    Ted Belytschko, Nonlinear Finite Elements for Continua and Structures, 2014, (E4.4.6)
 */
class KRATOS_API(STRUCTURAL_APPLICATION) TotalLagrangianAxisymmetric : public TotalLagrangian
{

public:
    ///@name Type Definitions
    ///@{

    typedef TotalLagrangian BaseType;
    typedef BaseType::IntegrationPointsArrayType IntegrationPointsArrayType;

    KRATOS_CLASS_POINTER_DEFINITION( TotalLagrangianAxisymmetric );

    ///@}
    ///@name Life Cycle
    ///@{

    /// Default constructor.
    TotalLagrangianAxisymmetric( IndexType NewId, GeometryType::Pointer pGeometry );
    TotalLagrangianAxisymmetric( IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties );

    /// Destructor.
    virtual ~TotalLagrangianAxisymmetric();


    ///@}
    ///@name Operators
    ///@{


    ///@}
    ///@name Operations
    ///@{

    Element::Pointer Create( IndexType NewId, NodesArrayType const& ThisNodes,  PropertiesType::Pointer pProperties ) const override;

    Element::Pointer Create( IndexType NewId, GeometryType::Pointer pGeom, PropertiesType::Pointer pProperties ) const override;

    ///@}
    ///@name Access
    ///@{


    ///@}
    ///@name Inquiry
    ///@{


    ///@}
    ///@name Input and output
    ///@{

    /// Turn back information as a string.
    std::string Info() const override
    {
        return "TotalLagrangianAxisymmetric";
    }

    ///@}
    ///@name Friends
    ///@{


    ///@}

protected:
    ///@name Protected static Member Variables
    ///@{


    ///@}
    ///@name Protected member Variables
    ///@{


    ///@}
    ///@name Protected Operators
    ///@{

    ///@}
    ///@name Protected Operations
    ///@{

    unsigned int GetStrainSize( unsigned int dim ) const override { return 4; }

    unsigned int GetFSize( unsigned int dim ) const override { return 3; }

    void CalculateF( Matrix& F, const Vector& N, const Matrix& DN_DX, const Matrix& CurrentDisp ) const override;

    void CalculateB( Matrix& B, const Matrix& F, const Vector& N, const Matrix& DN_DX ) const override;

    void CalculateStrain( const Matrix& C, Vector& StrainVector ) const override;

    double GetIntegrationWeight( double Weight, const Vector& N ) const override;

    void CalculateAndAddKg(
        MatrixType& K,
        const Vector& N,
        const Matrix& DN_DX,
        const Vector& StressVector,
        double Weight
    ) const override;

    ///@}
    ///@name Serialization
    ///@{

    friend class Serializer;

    // A private default constructor necessary for serialization
    TotalLagrangianAxisymmetric() {}

    void save( Serializer& rSerializer ) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS( rSerializer,  BaseType );
    }

    void load( Serializer& rSerializer ) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS( rSerializer,  BaseType );
    }

    ///@}
    ///@name Protected  Access
    ///@{


    ///@}
    ///@name Protected Inquiry
    ///@{


    ///@}
    ///@name Protected LifeCycle
    ///@{


    ///@}

private:
    ///@name Static Member Variables
    ///@{

    ///@}
    ///@name Member Variables
    ///@{

    ///@}
    ///@name Private Operators
    ///@{

    ///@}
    ///@name Private Operations
    ///@{


    ///@}
    ///@name Private  Access
    ///@{


    ///@}
    ///@name Private Inquiry
    ///@{


    ///@}
    ///@name Un accessible methods
    ///@{

    /// Assignment operator.
    //TotalLagrangianAxisymmetric& operator=(const TotalLagrangianAxisymmetric& rOther);

    /// Copy constructor.
    //TotalLagrangianAxisymmetric(const TotalLagrangianAxisymmetric& rOther);


    ///@}

}; // Class TotalLagrangianAxisymmetric

///@}
///@name Type Definitions
///@{


///@}
///@name Input and output
///@{


///@}

}  // namespace Kratos.

#endif // KRATOS_TOTAL_LAGRANGIAN_AXISYMMETRIC_INCLUDED defined
