//
//   Project Name:        KratosStructuralApplication
//   Created by:          $Author: hbui $
//   Date:                $Date: 11 Oct 2023 $
//
//


#if !defined(KRATOS_FINITE_STRAIN_AXISYMMETRIC_INCLUDED )
#define  KRATOS_FINITE_STRAIN_AXISYMMETRIC_INCLUDED



// System includes


// External includes


// Project includes
#include "custom_elements/finite_strain.h"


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
 * Extend the finite strain element for Axisymmetric problem
 * Reference:
 * +    Ted Belytschko, Nonlinear Finite Elements for Continua and Structures, 2014, (E4.4.6)
 */
class KRATOS_API(STRUCTURAL_APPLICATION) FiniteStrainAxisymmetric : public FiniteStrain
{

public:
    ///@name Type Definitions
    ///@{

    typedef FiniteStrain BaseType;

    KRATOS_CLASS_POINTER_DEFINITION( FiniteStrainAxisymmetric );

    ///@}
    ///@name Life Cycle
    ///@{

    /// Default constructor.
    FiniteStrainAxisymmetric( IndexType NewId, GeometryType::Pointer pGeometry );
    FiniteStrainAxisymmetric( IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties );

    /// Destructor.
    virtual ~FiniteStrainAxisymmetric();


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
        return "FiniteStrainAxisymmetric";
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

    unsigned int GetGSize( unsigned int dim ) const override { return 5; }

    void CalculateB( Matrix& B_Operator, const VectorType& N, const Matrix& DN_DX, const Matrix& CurrentDisp ) const override;

    void CalculateG( Matrix& G_Operator, const VectorType& N, const Matrix& DN_DX ) const override;

    void CalculateG( Matrix& G_Operator, const VectorType& N, const Matrix& DN_DX, const Matrix& CurrentDisp ) const override;

    void CalculateF( Matrix& F, const Matrix& G_Operator, const Matrix& CurrentDisp ) const override;

    void CalculateStrain( const MatrixType& B, Vector& StrainVector ) const override;

    double GetIntegrationWeight( double Weight, const VectorType& N, const Matrix& CurrentDisp ) const override;

    ///@}
    ///@name Serialization
    ///@{

    friend class Serializer;

    // A private default constructor necessary for serialization
    FiniteStrainAxisymmetric() {}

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
    //FiniteStrainAxisymmetric& operator=(const FiniteStrainAxisymmetric& rOther);

    /// Copy constructor.
    //FiniteStrainAxisymmetric(const FiniteStrainAxisymmetric& rOther);


    ///@}

}; // Class FiniteStrainAxisymmetric

///@}
///@name Type Definitions
///@{


///@}
///@name Input and output
///@{


///@}

}  // namespace Kratos.

#endif // KRATOS_FINITE_STRAIN_AXISYMMETRIC_INCLUDED defined
