/* *********************************************************
*
*   Project Name:        KratosStructuralApplication
*   Last Modified by:    $Author: Jelena$
*   Date:                $Date:  $
*
* ***********************************************************/

#if !defined(KRATOS_POINT_POINT_JOINT_CONDITION_H_INCLUDED )
#define  KRATOS_POINT_POINT_JOINT_CONDITION_H_INCLUDED

// System includes

// External includes

// Project includes
#include "includes/condition.h"

namespace Kratos
{
/**
 * Joint condition to link 2 nodes by means of a 6x6 arbitrary stiffness matrix
 */
class PointPointJointCondition : public Condition
{

public:
    typedef Condition BaseType;
    typedef BaseType::EquationIdVectorType EquationIdVectorType;
    typedef BaseType::MatrixType LHS_ContributionType;

    typedef Condition::GeometryType::Pointer PointerGeometryType;

    // Counted pointer of PointPointContactLink
    KRATOS_CLASS_POINTER_DEFINITION(PointPointJointCondition);

    /**
     * Default constructor.
     */
    PointPointJointCondition( IndexType NewId, GeometryType::Pointer pGeometry);

    PointPointJointCondition( IndexType NewId, GeometryType::Pointer pGeometry,
                           PropertiesType::Pointer pProperties);

//     PointPointJointCondition( IndexType NewId, NodesArrayType const& ThisNodes);

    /**
     * Custom constructor.
     */
    PointPointJointCondition( IndexType NewId, Node<3>::Pointer const& node1, Node<3>::Pointer const& node2, PropertiesType::Pointer pProperties );

    PointPointJointCondition( IndexType NewId, NodesArrayType const& ThisNodes, PropertiesType::Pointer pProperties );


    /**
     * Destructor.
     */
    virtual ~PointPointJointCondition();

    /**
     * Operations.
     */
    Condition::Pointer Create( IndexType NewId,
                               NodesArrayType const& ThisNodes,
                               PropertiesType::Pointer pProperties) const;

    Condition::Pointer Create( IndexType NewId,
                               GeometryType::Pointer pGeom,
                               PropertiesType::Pointer pProperties) const;

    /**
     * Calculates the local system contributions for this contact element
     */
    void CalculateLocalSystem( MatrixType& rLeftHandSideMatrix,
                               VectorType& rRightHandSideVector,
                               const ProcessInfo& rCurrentProcessInfo);

    void CalculateRightHandSide( VectorType& rRightHandSideVector,
                                 const ProcessInfo& rCurrentProcessInfo);

    void EquationIdVector( EquationIdVectorType& rResult,
                           const ProcessInfo& rCurrentProcessInfo) const;

    void GetDofList( DofsVectorType& ConditionalDofList,
                     const ProcessInfo& CurrentProcessInfo) const;

//     void SetValue( const Variable<Matrix>& rThisVariable, const Matrix& rValue, const ProcessInfo& rCurrentProcessInfo );


private:
    void CalculateAll( MatrixType& rLeftHandSideMatrix,
                       VectorType& rRightHandSideVector,
                       const ProcessInfo& rCurrentProcessInfo,
                       bool CalculateStiffnessMatrixFlag,
                       bool CalculateResidualVectorFlag);

//     MatrixType mStiffnessMatrix;

    friend class Serializer;

    // A private default constructor necessary for serialization
    PointPointJointCondition() {};

    virtual void save(Serializer& rSerializer) const
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Condition );
    }

    virtual void load(Serializer& rSerializer)
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Condition );
    }

}; // Class PointPointJointCondition
}  // namespace Kratos.

#endif // KRATOS_POINT_POINT_JOINT_CONDITION_H_INCLUDED  defined
