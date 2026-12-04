//
//   Project Name:        KratosStructuralApplication
//   Modified by:         $Author: hbui $
//   Date:                $Date: 14 Feb 2022 $
//
//

#if !defined(KRATOS_KINEMATIC_LINEAR_AXISYMMETRIC_INCLUDED )
#define  KRATOS_KINEMATIC_LINEAR_AXISYMMETRIC_INCLUDED

// System includes

// External includes

// Project includes
#include "custom_elements/kinematic_linear.h"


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
 * Define a small strain element with strain measure as Infinitesimal strain and stress measure as Cauchy stress for Axisymmetric problem
 * Reference:
 * +    Ted Belytschko, Nonlinear Finite Elements for Continua and Structures, 2014, (E4.4.6)
 */
class KRATOS_API(STRUCTURAL_APPLICATION) KinematicLinearAxisymmetric : public KinematicLinear
{

public:
    ///@name Type Definitions
    ///@{

    typedef KinematicLinear BaseType;

    typedef typename BaseType::ElementType ElementType;

    typedef typename BaseType::IndexType IndexType;

    typedef typename BaseType::DataType DataType;

    typedef typename BaseType::NodesArrayType NodesArrayType;

    typedef typename BaseType::GeometryType GeometryType;

    typedef typename BaseType::PropertiesType PropertiesType;

    KRATOS_CLASS_POINTER_DEFINITION( KinematicLinearAxisymmetric );

    ///@}
    ///@name Life Cycle
    ///@{

    /// Default constructor.
    KinematicLinearAxisymmetric( IndexType NewId, GeometryType::Pointer pGeometry );
    KinematicLinearAxisymmetric( IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties );

    /// Destructor.
    ~KinematicLinearAxisymmetric() override;

    ///@}
    ///@name Operators
    ///@{


    ///@}
    ///@name Operations
    ///@{

    typename ElementType::Pointer Create( IndexType NewId, NodesArrayType const& ThisNodes, PropertiesType::Pointer pProperties ) const override;

    typename ElementType::Pointer Create( IndexType NewId, GeometryType::Pointer pGeom, PropertiesType::Pointer pProperties ) const override;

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
        return "KinematicLinearAxisymmetric";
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

    void CalculateBoperator( MatrixType& B_Operator, const Vector& N, const MatrixType& DN_DX ) const override;

    void CalculateBBaroperator( MatrixType& B_Operator, const MatrixType& DN_DX, const MatrixType& Bdil_bar ) const override;

    unsigned int GetStrainSize( const unsigned int dim ) const override
    {
        return 4;
    }

    double GetIntegrationWeight( double Weight, const VectorType& N ) const override;

    ///@}
    ///@name Serialization
    ///@{

    friend class Serializer;

    // A private default constructor necessary for serialization
    KinematicLinearAxisymmetric() {}

    void save( Serializer& rSerializer ) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS( rSerializer, BaseType );
    }

    void load( Serializer& rSerializer ) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS( rSerializer, BaseType );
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
    //KinematicLinearAxisymmetric& operator=(const KinematicLinearAxisymmetric& rOther);

    /// Copy constructor.
    //KinematicLinearAxisymmetric(const KinematicLinearAxisymmetric& rOther);

    ///@}

}; // Class KinematicLinearAxisymmetric

///@}
///@name Type Definitions
///@{


///@}
///@name Input and output
///@{


///@}

}  // namespace Kratos.

#endif // KRATOS_KINEMATIC_LINEAR_AXISYMMETRIC_INCLUDED defined
