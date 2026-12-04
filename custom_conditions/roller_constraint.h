/* *********************************************************
*
*   Project Name:        KratosStructuralApplication
*   Last Modified by:    $Author: hbui$
*   Date:                $Date: 18 Aug 2023 $
*
* ***********************************************************/

#if !defined(KRATOS_ROLLER_CONSTRAINT_CONDITION_H_INCLUDED )
#define  KRATOS_ROLLER_CONSTRAINT_CONDITION_H_INCLUDED

// System includes

// External includes

// Project includes
#include "includes/condition.h"

namespace Kratos
{
/**
 * The roller constraint is used to restraint the motion in normal direction, while
 * allowing motion in the tangential direction. This condition enforce the roller contraint
 * weakly by integrating over the line/surface.
 * Reference:
 *  + https://doc.comsol.com/5.5/doc/com.comsol.help.sme/sme_ug_theory.06.60.html
 * The constraint:
 *  u \cdot n = 0
 * The weak form:
 *  r = lambda * (u \cdot n)
 */
class KRATOS_API(STRUCTURAL_APPLICATION) RollerConstraint : public Condition
{
public:
    typedef Condition BaseType;
    typedef BaseType::EquationIdVectorType EquationIdVectorType;
    typedef BaseType::MatrixType LHS_ContributionType;

    typedef Condition::GeometryType::Pointer PointerGeometryType;

    // Counted pointer of PointPointContactLink
    KRATOS_CLASS_POINTER_DEFINITION(RollerConstraint);

    /**
     * Default constructor.
     */
    RollerConstraint( IndexType NewId, GeometryType::Pointer pGeometry);

    RollerConstraint( IndexType NewId, GeometryType::Pointer pGeometry,
                           PropertiesType::Pointer pProperties);

    /**
     * Custom constructor.
     */
    RollerConstraint( IndexType NewId, Node<3>::Pointer const& node1, Node<3>::Pointer const& node2, Node<3>::Pointer const& node3, PropertiesType::Pointer pProperties );

    RollerConstraint( IndexType NewId, NodesArrayType const& ThisNodes, PropertiesType::Pointer pProperties );

    /**
     * Destructor.
     */
    virtual ~RollerConstraint();

    /**
     * Operations.
     */

    IntegrationMethod GetIntegrationMethod() const final {return mThisIntegrationMethod;}

    void Initialize(const ProcessInfo& rCurrentProcessInfo) final;

    Condition::Pointer Create( IndexType NewId,
                               NodesArrayType const& ThisNodes,
                               PropertiesType::Pointer pProperties) const final;

    Condition::Pointer Create( IndexType NewId,
                               GeometryType::Pointer pGeom,
                               PropertiesType::Pointer pProperties) const final;

    void CalculateLocalSystem( MatrixType& rLeftHandSideMatrix,
                               VectorType& rRightHandSideVector,
                               const ProcessInfo& rCurrentProcessInfo) final;

    void CalculateRightHandSide( VectorType& rRightHandSideVector,
                                 const ProcessInfo& rCurrentProcessInfo) final;

    void EquationIdVector( EquationIdVectorType& rResult,
                           const ProcessInfo& rCurrentProcessInfo) const final;

    void GetDofList( DofsVectorType& ConditionalDofList,
                     const ProcessInfo& CurrentProcessInfo) const final;

    std::string Info() const final
    {
        return "RollerConstraint";
    }

private:

    IntegrationMethod mThisIntegrationMethod;

    void CalculateAll( MatrixType& rLeftHandSideMatrix,
                       VectorType& rRightHandSideVector,
                       const ProcessInfo& rCurrentProcessInfo,
                       bool CalculateStiffnessMatrixFlag,
                       bool CalculateResidualVectorFlag);

    friend class Serializer;

    // A private default constructor necessary for serialization
    RollerConstraint() {};

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Condition );
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Condition );
    }

}; // Class RollerConstraint
}  // namespace Kratos.

#endif // KRATOS_ROLLER_CONSTRAINT_CONDITION_H_INCLUDED  defined
