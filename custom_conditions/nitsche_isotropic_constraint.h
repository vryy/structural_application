/* *********************************************************
*
*   Project Name:        KratosStructuralApplication
*   Last Modified by:    $Author: hbui$
*   Date:                $Date: 9 Feb 2018 $
*
* ***********************************************************/

#if !defined(KRATOS_NITSCHE_ISOTROPIC_CONSTRAINT_CONDITION_H_INCLUDED )
#define  KRATOS_NITSCHE_ISOTROPIC_CONSTRAINT_CONDITION_H_INCLUDED

// System includes

// External includes

// Project includes
#include "includes/condition.h"

namespace Kratos
{
/**
 * Weakly enforced boundary condition using Nitsche method for linear elasticity.
 * REF: TN7
 */
class NitscheIsotropicConstraint : public Condition
{

public:
    typedef Condition BaseType;
    typedef BaseType::EquationIdVectorType EquationIdVectorType;
    typedef BaseType::MatrixType LHS_ContributionType;

    typedef Condition::GeometryType::Pointer PointerGeometryType;
    typedef Condition::GeometryType::CoordinatesArrayType CoordinatesArrayType;

    // Counted pointer of PointPointContactLink
    KRATOS_CLASS_POINTER_DEFINITION(NitscheIsotropicConstraint);

    /**
     * Default constructor.
     */
    NitscheIsotropicConstraint( IndexType NewId, GeometryType::Pointer pGeometry);

    NitscheIsotropicConstraint( IndexType NewId, GeometryType::Pointer pGeometry,
                           PropertiesType::Pointer pProperties);

    /**
     * Destructor.
     */
    virtual ~NitscheIsotropicConstraint();

    /**
     * Operations.
     */
    Condition::Pointer Create( IndexType NewId,
                               NodesArrayType const& ThisNodes,
                               PropertiesType::Pointer pProperties) const;

    Condition::Pointer Create( IndexType NewId,
                               GeometryType::Pointer pGeom,
                               PropertiesType::Pointer pProperties) const;

    virtual void Initialize(const ProcessInfo& rCurrentProcessInfo);

    virtual void CalculateLocalSystem( MatrixType& rLeftHandSideMatrix,
                               VectorType& rRightHandSideVector,
                               const ProcessInfo& rCurrentProcessInfo);

    virtual void CalculateRightHandSide( VectorType& rRightHandSideVector,
                                 const ProcessInfo& rCurrentProcessInfo);

    virtual void EquationIdVector( EquationIdVectorType& rResult,
                           const ProcessInfo& rCurrentProcessInfo) const;

    virtual void GetDofList( DofsVectorType& ConditionalDofList,
                     const ProcessInfo& CurrentProcessInfo) const;

    virtual int Check( const ProcessInfo& rCurrentProcessInfo );

private:

    IntegrationMethod mThisIntegrationMethod;

    void CalculateAll( MatrixType& rLeftHandSideMatrix,
                       VectorType& rRightHandSideVector,
                       const ProcessInfo& rCurrentProcessInfo,
                       bool CalculateStiffnessMatrixFlag,
                       bool CalculateResidualVectorFlag);

    void CalculateInterpolationOperator( const unsigned int& Dim, Matrix& N_Operator, Vector& Ncontainer );

    void CalculateNoperator( const unsigned int& Dim, Matrix& N_Operator, const Vector& n );

    void CalculateBoperator( Matrix& B_Operator, const Matrix& DN_DX );

    void CalculateElasticMatrix2DPlaneStrain( Matrix& C, const double& E, const double& NU );

    void CalculateElasticMatrix3D( Matrix& C, const double& E, const double& NU );

    friend class Serializer;

    // A private default constructor necessary for serialization
    NitscheIsotropicConstraint() {};

    virtual void save(Serializer& rSerializer) const
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Condition );
    }

    virtual void load(Serializer& rSerializer)
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Condition );
    }

}; // Class NitscheIsotropicConstraint
}  // namespace Kratos.

#endif // KRATOS_NITSCHE_ISOTROPIC_CONSTRAINT_CONDITION_H_INCLUDED  defined

