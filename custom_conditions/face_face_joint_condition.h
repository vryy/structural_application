/* *********************************************************
*
*   Project Name:        KratosStructuralApplication
*   Last Modified by:    $Author: hbui$
*   Date:                $Date: 6 Dec 2017 $
*
* ***********************************************************/

#if !defined(KRATOS_FACE_FACE_JOINT_CONDITION_H_INCLUDED )
#define  KRATOS_FACE_FACE_JOINT_CONDITION_H_INCLUDED

// System includes

// External includes

// Project includes
#include "includes/condition.h"

namespace Kratos
{
/**
 * Joint condition between two surfaces/lines using Penalty method.
 * This condition requires that the two surfaces are matching geometrically and parametrically. If the surface does not match either geometrically or parametrically then the joint model using mortar shall be used.
 * The integration of the virtual works resulted by joint will be performed on the first surface.
 * This condition cannot be used in mdpa because it needs two surfaces from two conditions.
 * In post-processing, this condition will be represented as a line between two first nodes of the surfaces.
 */
class FaceFaceJointCondition : public Condition
{

public:
    typedef Condition BaseType;
    typedef BaseType::EquationIdVectorType EquationIdVectorType;
    typedef BaseType::GeometryType GeometryType;

    // Counted pointer of PointPointContactLink
    KRATOS_CLASS_POINTER_DEFINITION(FaceFaceJointCondition);

    /**
     * Custom constructor.
     */
    FaceFaceJointCondition( IndexType NewId, GeometryType::Pointer geom1, GeometryType::Pointer geom2, PropertiesType::Pointer pProperties );

    FaceFaceJointCondition( IndexType NewId, BaseType::Pointer cond1, BaseType::Pointer cond2, PropertiesType::Pointer pProperties );


    /**
     * Destructor.
     */
    virtual ~FaceFaceJointCondition();

    /**
     * Operations.
     */
    Condition::Pointer Create( IndexType NewId,
                               GeometryType::Pointer geom1, GeometryType::Pointer geom2,
                               PropertiesType::Pointer pProperties) const;

    Condition::Pointer Create( IndexType NewId,
                               BaseType::Pointer cond1, BaseType::Pointer cond2,
                               PropertiesType::Pointer pProperties) const;

    void Initialize(const ProcessInfo& rCurrentProcessInfo);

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

    IntegrationMethod mThisIntegrationMethod;
    GeometryType::Pointer mpGeom1;
    GeometryType::Pointer mpGeom2;

    void CalculateAll( MatrixType& rLeftHandSideMatrix,
                       VectorType& rRightHandSideVector,
                       const ProcessInfo& rCurrentProcessInfo,
                       bool CalculateStiffnessMatrixFlag,
                       bool CalculateResidualVectorFlag);

    friend class Serializer;

    // A private default constructor necessary for serialization
    FaceFaceJointCondition() {};

    virtual void save(Serializer& rSerializer) const
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Condition );
    }

    virtual void load(Serializer& rSerializer)
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Condition );
    }

}; // Class FaceFaceJointCondition
}  // namespace Kratos.

#endif // KRATOS_FACE_FACE_JOINT_CONDITION_H_INCLUDED  defined
