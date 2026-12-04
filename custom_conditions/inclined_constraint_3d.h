/* *********************************************************
*
*   Project Name:        KratosStructuralApplication
*   Last Modified by:    $Author: hbui$
*   Date:                $Date: 15 Dec 2017 $
*
* ***********************************************************/

#if !defined(KRATOS_INCLINED_CONSTRAINT_3D_CONDITION_H_INCLUDED )
#define  KRATOS_INCLINED_CONSTRAINT_3D_CONDITION_H_INCLUDED

// System includes

// External includes

// Project includes
#include "includes/condition.h"

namespace Kratos
{
/**
 * Constraint to enforce an inclined boundary condition in 3D using Lagrange multiplier method.
 * The sliding surface is defined by equation ax + by + cz + d = 0
 */
class InclinedConstraint3D : public Condition
{

public:
    typedef Condition BaseType;
    typedef BaseType::EquationIdVectorType EquationIdVectorType;
    typedef BaseType::MatrixType LHS_ContributionType;

    typedef Condition::GeometryType::Pointer PointerGeometryType;

    // Counted pointer of PointPointContactLink
    KRATOS_CLASS_POINTER_DEFINITION(InclinedConstraint3D);

    /**
     * Default constructor.
     */
    InclinedConstraint3D( IndexType NewId, GeometryType::Pointer pGeometry);

    InclinedConstraint3D( IndexType NewId, GeometryType::Pointer pGeometry,
                           PropertiesType::Pointer pProperties);

    /**
     * Custom constructor.
     */
    InclinedConstraint3D( IndexType NewId, Node<3>::Pointer const& node,
            const double& a, const double& b, const double& c, const double& d,
            PropertiesType::Pointer pProperties );

    /**
     * Destructor.
     */
    virtual ~InclinedConstraint3D();

    /**
     * Operations.
     */

    Condition::Pointer Create( IndexType NewId,
                               NodesArrayType const& ThisNodes,
                               PropertiesType::Pointer pProperties) const final;

    Condition::Pointer Create( IndexType NewId,
                               GeometryType::Pointer pGeom,
                               PropertiesType::Pointer pProperties) const final;

    /**
     * Calculates the local system contributions for this contact element
     */
    void CalculateLocalSystem( MatrixType& rLeftHandSideMatrix,
                               VectorType& rRightHandSideVector,
                               const ProcessInfo& rCurrentProcessInfo) final;

    void CalculateRightHandSide( VectorType& rRightHandSideVector,
                                 const ProcessInfo& rCurrentProcessInfo) final;

    void CalculateDampingMatrix( MatrixType& rDampMatrix,
                                 const ProcessInfo& rCurrentProcessInfo) final;

    void CalculateMassMatrix( MatrixType& rMassMatrix,
                              const ProcessInfo& rCurrentProcessInfo) final;

    void EquationIdVector( EquationIdVectorType& rResult,
                           const ProcessInfo& rCurrentProcessInfo) const final;

    void GetDofList( DofsVectorType& ConditionalDofList,
                     const ProcessInfo& CurrentProcessInfo) const final;

    ///@}
    ///@name Input and output
    ///@{

    /// Turn back information as a string.
    std::string Info() const final
    {
        std::stringstream ss;
        ss << "InclinedConstraint";
        return ss.str();
    }

    /// Print information about this object.
    void PrintInfo(std::ostream& rOStream) const final
    {
        rOStream << "InclinedConstraint3D #" << Id();
    }

    /// Print object's data.
    void PrintData(std::ostream& rOStream) const final
    {
        Condition::PrintData(rOStream);
    }

private:

    double mA, mB, mC, mD;

    void CalculateAll( MatrixType& rLeftHandSideMatrix,
                       VectorType& rRightHandSideVector,
                       const ProcessInfo& rCurrentProcessInfo,
                       bool CalculateStiffnessMatrixFlag,
                       bool CalculateResidualVectorFlag);

    friend class Serializer;

    // A private default constructor necessary for serialization
    InclinedConstraint3D() {};

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Condition );
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Condition );
    }

}; // Class InclinedConstraint3D
}  // namespace Kratos.

#endif // KRATOS_INCLINED_CONSTRAINT_3D_CONDITION_H_INCLUDED  defined

