/* *********************************************************
*
*   Project Name:        KratosStructuralApplication
*   Last Modified by:    $Author: hbui $
*   Date:                $Date: 8 Jun 2017 $
*
* ***********************************************************/

#if !defined(KRATOS_POINT_BEDDING_CONDITION_H_INCLUDED )
#define  KRATOS_POINT_BEDDING_CONDITION_H_INCLUDED

// System includes

// External includes

// Project includes
#include "includes/condition.h"

namespace Kratos
{
/**
 * Condition to assign bedding stiffness to node
 */
class PointBeddingCondition : public Condition
{

public:
    typedef Condition BaseType;
    typedef BaseType::EquationIdVectorType EquationIdVectorType;
    typedef BaseType::MatrixType LHS_ContributionType;

    typedef Condition::GeometryType::Pointer PointerGeometryType;

    // Counted pointer of PointPointContactLink
    KRATOS_CLASS_POINTER_DEFINITION(PointBeddingCondition);

    /**
     * Default constructor.
     */
    PointBeddingCondition( IndexType NewId, GeometryType::Pointer pGeometry);

    PointBeddingCondition( IndexType NewId, GeometryType::Pointer pGeometry,
                           PropertiesType::Pointer pProperties);

//     PointBeddingCondition( IndexType NewId, NodesArrayType const& ThisNodes);

    /**
     * Custom constructor.
     */
    PointBeddingCondition( IndexType NewId, Node<3>::Pointer const& pNode, PropertiesType::Pointer pProperties );

    PointBeddingCondition( IndexType NewId, NodesArrayType const& ThisNodes, PropertiesType::Pointer pProperties );


    /**
     * Destructor.
     */
    virtual ~PointBeddingCondition();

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

private:
    void CalculateAll( MatrixType& rLeftHandSideMatrix,
                       VectorType& rRightHandSideVector,
                       const ProcessInfo& rCurrentProcessInfo,
                       bool CalculateStiffnessMatrixFlag,
                       bool CalculateResidualVectorFlag);

    friend class Serializer;

    // A private default constructor necessary for serialization
    PointBeddingCondition() {};

    virtual void save(Serializer& rSerializer) const
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Condition );
    }

    virtual void load(Serializer& rSerializer)
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Condition );
    }

}; // Class PointBeddingCondition
}  // namespace Kratos.

#endif // KRATOS_POINT_BEDDING_CONDITION_H_INCLUDED  defined
