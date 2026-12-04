//
//   Project Name:        KratosStructuralApplication
//   Modified by:         $Author: hbui $
//   Date:                $Date: 14 Sep 2023 $
//
//

#if !defined(KRATOS_UPDATED_LAGRANGIAN_INCLUDED )
#define  KRATOS_UPDATED_LAGRANGIAN_INCLUDED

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
 * This extension of the FiniteStrain element calculates the Jacobian in relative to the current position of the node.
 * Therefore, it allows for calculation with updated Jacobian. This can be controlled by updating the position
 * of the node via MoveMeshFlag.
 * Furthermore, the constitutive law must be formulated to use incremental multiplicative deformation gradient.
 */
class UpdatedLagrangian : public FiniteStrain
{

public:
    ///@name Type Definitions
    ///@{

    typedef FiniteStrain BaseType;

    KRATOS_CLASS_POINTER_DEFINITION( UpdatedLagrangian );

    ///@}
    ///@name Life Cycle
    ///@{

    /// Default constructor.
    UpdatedLagrangian( IndexType NewId, GeometryType::Pointer pGeometry );
    UpdatedLagrangian( IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties );

    /// Destructor.
    virtual ~UpdatedLagrangian();

    ///@}
    ///@name Operators
    ///@{


    ///@}
    ///@name Operations
    ///@{

    Element::Pointer Create( IndexType NewId, NodesArrayType const& ThisNodes,  PropertiesType::Pointer pProperties ) const override;

    Element::Pointer Create( IndexType NewId, GeometryType::Pointer pGeom, PropertiesType::Pointer pProperties ) const override;

    void Initialize(const ProcessInfo& rCurrentProcessInfo) override;

    void FinalizeSolutionStep(const ProcessInfo& CurrentProcessInfo) override;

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
        return "UpdatedLagrangian";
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

    void CalculateAll(MatrixType& rLeftHandSideMatrix, VectorType& rRightHandSideVector,
                      const ProcessInfo& rCurrentProcessInfo,
                      bool CalculateStiffnessMatrixFlag,
                      bool CalculateResidualVectorFlag) override;

    ///@}
    ///@name Serialization
    ///@{

    friend class Serializer;

    // A private default constructor necessary for serialization
    UpdatedLagrangian() {}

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

    std::vector<MatrixType> mCurrentF;
    std::vector<MatrixType> mLastF;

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
    //UpdatedLagrangian& operator=(const UpdatedLagrangian& rOther);

    /// Copy constructor.
    //UpdatedLagrangian(const UpdatedLagrangian& rOther);

    ///@}

}; // Class UpdatedLagrangian

///@}
///@name Type Definitions
///@{


///@}
///@name Input and output
///@{

///@}

}  // namespace Kratos.

#endif // KRATOS_UPDATED_LAGRANGIAN_INCLUDED defined
