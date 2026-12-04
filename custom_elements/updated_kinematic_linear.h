//
//   Project Name:        KratosStructuralApplication
//   Modified by:         $Author: hbui $
//   Date:                $Date: 13 Sep 2023 $
//
//

#if !defined(KRATOS_UPDATED_KINEMATIC_LINEAR_INCLUDED )
#define  KRATOS_UPDATED_KINEMATIC_LINEAR_INCLUDED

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
 * This extension of the KinematicLinear element calculates the Jacobian using the current position of the node.
 * Therefore, it allows for calculation with updated Jacobian. This can be controlled by updating the position
 * of the node via MoveMeshFlag. It is noted that, the update of the nodal coordinates should be after the step is converged.
 * Otherwise, it may lead to nonconvergence since the Jacobian is not frozen during step iteration.
 * If MoveMeshFlag is not used, this element will behave similar to KinematicLinear element.
 * Furthermore, the constitutive law must be formulated to use incremental strain instead of total strain.
 */
class UpdatedKinematicLinear : public KinematicLinear
{

public:
    ///@name Type Definitions
    ///@{

    typedef KinematicLinear BaseType;

    KRATOS_CLASS_POINTER_DEFINITION( UpdatedKinematicLinear );

    ///@}
    ///@name Life Cycle
    ///@{

    /// Default constructor.
    UpdatedKinematicLinear( IndexType NewId, GeometryType::Pointer pGeometry );
    UpdatedKinematicLinear( IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties );

    /// Destructor.
    virtual ~UpdatedKinematicLinear();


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
        return "UpdatedKinematicLinear";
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

    void CalculateJacobian( GeometryType::JacobiansType& J0, const IntegrationMethod ThisIntegrationMethod ) const override;

    ///@}
    ///@name Serialization
    ///@{

    friend class Serializer;

    // A private default constructor necessary for serialization
    UpdatedKinematicLinear() {}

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
    //UpdatedKinematicLinear& operator=(const UpdatedKinematicLinear& rOther);

    /// Copy constructor.
    //UpdatedKinematicLinear(const UpdatedKinematicLinear& rOther);


    ///@}

}; // Class UpdatedKinematicLinear

///@}
///@name Type Definitions
///@{


///@}
///@name Input and output
///@{


/// input stream function
/*  inline std::istream& operator >> (std::istream& rIStream,
                   UpdatedKinematicLinear& rThis);
*/
/// output stream function
/*  inline std::ostream& operator << (std::ostream& rOStream,
                   const UpdatedKinematicLinear& rThis)
           {
                   rThis.PrintInfo(rOStream);
                   rOStream << std::endl;
                   rThis.PrintData(rOStream);

                   return rOStream;
}*/
///@}

}  // namespace Kratos.

#endif // KRATOS_UPDATED_KINEMATIC_LINEAR_INCLUDED defined


