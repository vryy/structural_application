/* *********************************************************
*
*   Project Name:        KratosStructuralApplication
*   Last Modified by:    $Author: hbui$
*   Date:                $Date: 17 Oct 2017 $
*
* ***********************************************************/

#if !defined(KRATOS_COLLINEAR_CONSTRAINT_CONDITION_H_INCLUDED )
#define  KRATOS_COLLINEAR_CONSTRAINT_CONDITION_H_INCLUDED

// System includes

// External includes

// Project includes
#include "includes/condition.h"

namespace Kratos
{

/**
 * Collinear constraint to align 3 points in 2D.
 * This constraint ensures 3 collinear points will remain collinear.
 * Because the constraint is nonlinear, the Lagrange multiplier method is used. The Lagrange multiplier is stored at middle node.
 * The line description:
 *  (A)-----(C)-----(B)
 * The constraint:
 *  (yC-yA)/(xC-xA) = (yB-yA)/(xB-xA)  <=>  (xA*yB + xB*yC + xC*yA) - (xB*yA + xC*yB + xA*yC) = 0
 * The weak form:
 *  r = lambda*[(xA*yB + xB*yC + xC*yA) - (xB*yA + xC*yB + xA*yC)]
 * node C will carry the additional Lagrange multiplier dof
 */
class CollinearConstraint2D : public Condition
{

public:
    typedef Condition BaseType;
    typedef BaseType::EquationIdVectorType EquationIdVectorType;

    KRATOS_CLASS_POINTER_DEFINITION(CollinearConstraint2D);

    /**
     * Default constructor.
     */
    CollinearConstraint2D( IndexType NewId, GeometryType::Pointer pGeometry);

    CollinearConstraint2D( IndexType NewId, GeometryType::Pointer pGeometry,
                           PropertiesType::Pointer pProperties);

    /**
     * Custom constructor.
     */
    CollinearConstraint2D( IndexType NewId, Node<3>::Pointer const& nodeA, Node<3>::Pointer const& nodeC, Node<3>::Pointer const& nodeB, PropertiesType::Pointer pProperties );

    CollinearConstraint2D( IndexType NewId, NodesArrayType const& ThisNodes, PropertiesType::Pointer pProperties );

    /**
     * Destructor.
     */
    virtual ~CollinearConstraint2D();

    /**
     * Operations.
     */
    Condition::Pointer Create( IndexType NewId,
                               NodesArrayType const& ThisNodes,
                               PropertiesType::Pointer pProperties ) const final;

    Condition::Pointer Create( IndexType NewId,
                               GeometryType::Pointer pGeom,
                               PropertiesType::Pointer pProperties ) const final;

    /**
     * Calculates the local system contributions for this contact element
     */
    void CalculateLocalSystem( MatrixType& rLeftHandSideMatrix,
                               VectorType& rRightHandSideVector,
                               const ProcessInfo& rCurrentProcessInfo ) final;

    void CalculateRightHandSide( VectorType& rRightHandSideVector,
                                 const ProcessInfo& rCurrentProcessInfo ) final;

    void EquationIdVector( EquationIdVectorType& rResult,
                           const ProcessInfo& rCurrentProcessInfo ) const final;

    void GetDofList( DofsVectorType& ConditionalDofList,
                     const ProcessInfo& CurrentProcessInfo ) const final;

    std::string Info() const final
    {
        return "CollinearConstraint";
    }

private:

    void CalculateAll( MatrixType& rLeftHandSideMatrix,
                       VectorType& rRightHandSideVector,
                       const ProcessInfo& rCurrentProcessInfo,
                       bool CalculateStiffnessMatrixFlag,
                       bool CalculateResidualVectorFlag );

    friend class Serializer;

    // A private default constructor necessary for serialization
    CollinearConstraint2D() {};

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Condition );
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Condition );
    }

}; // Class CollinearConstraint2D

}  // namespace Kratos.

#endif // KRATOS_COLLINEAR_CONSTRAINT_CONDITION_H_INCLUDED  defined
