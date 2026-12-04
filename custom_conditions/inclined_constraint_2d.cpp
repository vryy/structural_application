/* *********************************************************
*
*   Project Name:        KratosStructuralApplication
*   Last Modified by:    $Author: hbui $
*   Date:                $Date: 15 Dec 2017 $
*
* ***********************************************************/

// System includes

// External includes

// Project includes
#include "geometries/point_2d.h"
#include "structural_application_variables.h"
#include "custom_utilities/sd_math_utils.h"
#include "custom_conditions/inclined_constraint_2d.h"

namespace Kratos
{
//************************************************************************************
//************************************************************************************
InclinedConstraint2D::InclinedConstraint2D( IndexType NewId,
        GeometryType::Pointer pGeometry) :
    Condition( NewId, pGeometry )
{
}

InclinedConstraint2D::InclinedConstraint2D( IndexType NewId, GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties) :
    Condition( NewId, pGeometry, pProperties )
{
}

InclinedConstraint2D::InclinedConstraint2D( IndexType NewId, Node<3>::Pointer const& node,
        const double& a, const double& b, const double& c,
        PropertiesType::Pointer pProperties )
    : Condition( NewId, GeometryType::Pointer( new Point2D<Node<3> >( node ) ), pProperties )
    , mA(a), mB(b), mC(c)
{
}

//************************************************************************************
//**** life cycle ********************************************************************
//************************************************************************************

Condition::Pointer InclinedConstraint2D::Create( IndexType NewId,
        NodesArrayType const& ThisNodes,
        PropertiesType::Pointer pProperties) const
{
     return Condition::Pointer( new InclinedConstraint2D(NewId, GetGeometry().Create(ThisNodes),
                                pProperties));
}

Condition::Pointer InclinedConstraint2D::Create( IndexType NewId,
        GeometryType::Pointer pGeom,
        PropertiesType::Pointer pProperties) const
{
     return Condition::Pointer( new InclinedConstraint2D(NewId, pGeom,
                                pProperties));
}

/**
 * Destructor. Never to be called manually
 */
InclinedConstraint2D::~InclinedConstraint2D()
{
}


//************************************************************************************
//************************************************************************************

/**
 * calculates only the RHS vector (certainly to be removed due to contact algorithm)
 */
void InclinedConstraint2D::CalculateRightHandSide( VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo)
{

    //calculation flags
    bool CalculateStiffnessMatrixFlag = false;
    bool CalculateResidualVectorFlag  = true;

    MatrixType matrix = Matrix();
    CalculateAll(matrix, rRightHandSideVector,
                 rCurrentProcessInfo,
                 CalculateStiffnessMatrixFlag,
                 CalculateResidualVectorFlag);
}

//************************************************************************************
//************************************************************************************

/**
 * calculates this contact element's local contributions
 */
void InclinedConstraint2D::CalculateLocalSystem( MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo)
{
    //calculation flags
    bool CalculateStiffnessMatrixFlag = true;
    bool CalculateResidualVectorFlag  = true;

    CalculateAll(rLeftHandSideMatrix, rRightHandSideVector,
                 rCurrentProcessInfo,
                 CalculateStiffnessMatrixFlag,
                 CalculateResidualVectorFlag);
}

//************************************************************************************
//************************************************************************************

void InclinedConstraint2D::CalculateDampingMatrix( MatrixType& rDampMatrix, const ProcessInfo& rCurrentProcessInfo )
{
    rDampMatrix.resize(0, 0, false);
}

//************************************************************************************
//************************************************************************************

void InclinedConstraint2D::CalculateMassMatrix( MatrixType& rMassMatrix, const ProcessInfo& rCurrentProcessInfo )
{
    rMassMatrix.resize(0, 0, false);
}

//************************************************************************************
//************************************************************************************
/**
 * calculates the contact related contributions to the system
 * Does nothing as assembling is to be switched to linking objects
 */
void InclinedConstraint2D::CalculateAll( MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo,
        bool CalculateStiffnessMatrixFlag,
        bool CalculateResidualVectorFlag)
{
    unsigned int MatSize = 3;

    //resize as needed the LHS
    if ( CalculateResidualVectorFlag == true || CalculateStiffnessMatrixFlag == true ) //calculation of the matrix is required
    {
        if ( rLeftHandSideMatrix.size1() != MatSize || rLeftHandSideMatrix.size2() != MatSize )
            rLeftHandSideMatrix.resize( MatSize, MatSize, false );

        noalias( rLeftHandSideMatrix ) = ZeroMatrix( MatSize, MatSize ); //resetting LHS
    }

    //resizing as needed the RHS
    if ( CalculateResidualVectorFlag == true ) //calculation of the matrix is required
    {
        //resize the RHS=force vector if its size is not correct
        if ( rRightHandSideVector.size() != MatSize )
            rRightHandSideVector.resize( MatSize, false );

        noalias( rRightHandSideVector ) = ZeroVector( MatSize ); //resetting RHS
    }

    double dX = GetGeometry()[0].GetSolutionStepValue(DISPLACEMENT_X);
    double dY = GetGeometry()[0].GetSolutionStepValue(DISPLACEMENT_Y);

    double lambda = GetGeometry()[0].GetSolutionStepValue(LAGRANGE_MULTIPLIER_CONSTRAINT);

    rRightHandSideVector(0) = lambda * mA;
    rRightHandSideVector(1) = lambda * mB;
    rRightHandSideVector(2) = mA*dX + mB*dY + mC;

    rLeftHandSideMatrix(0, 0) = 0.0;
    rLeftHandSideMatrix(0, 1) = 0.0;
    rLeftHandSideMatrix(0, 2) = -mA;

    rLeftHandSideMatrix(1, 0) = 0.0;
    rLeftHandSideMatrix(1, 1) = 0.0;
    rLeftHandSideMatrix(1, 2) = -mB;

    rLeftHandSideMatrix(2, 0) = -mA;
    rLeftHandSideMatrix(2, 1) = -mB;
    rLeftHandSideMatrix(2, 2) = 0.0;

//    KRATOS_WATCH( rLeftHandSideMatrix )
//    KRATOS_WATCH( rRightHandSideVector )
}

//************************************************************************************
//************************************************************************************

void InclinedConstraint2D::EquationIdVector( EquationIdVectorType& rResult,
        const ProcessInfo& CurrentProcessInfo) const
{
    //determining size of DOF list
    //dimension of space
    unsigned int dim = GetGeometry().WorkingSpaceDimension();
    rResult.resize(GetGeometry().size()*dim+1, false);
    for( unsigned int i = 0; i < GetGeometry().size(); ++i )
    {
        rResult[dim*i] = GetGeometry()[i].GetDof(DISPLACEMENT_X).EquationId();
        rResult[dim*i+1] = GetGeometry()[i].GetDof(DISPLACEMENT_Y).EquationId();
    }
    rResult[GetGeometry().size()*dim] = GetGeometry()[0].GetDof(LAGRANGE_MULTIPLIER_CONSTRAINT).EquationId();
}

//************************************************************************************
//************************************************************************************

void InclinedConstraint2D::GetDofList( DofsVectorType& ConditionalDofList,
                                        const ProcessInfo& CurrentProcessInfo) const
{
    //determining size of DOF list
    //dimension of space
    unsigned int dim = GetGeometry().WorkingSpaceDimension();
    ConditionalDofList.resize(GetGeometry().size()*dim+1);
    for( unsigned int i = 0; i < GetGeometry().size(); ++i )
    {
        ConditionalDofList[dim*i] = GetGeometry()[i].pGetDof(DISPLACEMENT_X);
        ConditionalDofList[dim*i+1] = GetGeometry()[i].pGetDof(DISPLACEMENT_Y);
    }
    ConditionalDofList[GetGeometry().size()*dim] = GetGeometry()[0].pGetDof(LAGRANGE_MULTIPLIER_CONSTRAINT);
}

} // Namespace Kratos
