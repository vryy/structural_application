
/* *********************************************************
*
*   Last Modified by:    $Author: nelson, hbui $
*   Date:                $Date: 14/3/2021 $
*   Revision:            $Revision: 1.4 $
*
*   Euler-Bernoulli beam element, 2-node (cubic Hermite) and 3-node (quintic Hermite).
*   See beam_element.h for the conventions.
*
* ***********************************************************/

// System includes
#include <cmath>

// External includes

// Project includes
#include "geometries/line_3d_2.h"
#include "utilities/math_utils.h"
#include "custom_elements/beam_element.h"
#include "structural_application_variables.h"



namespace Kratos
{
//*****************************************************************************
//*****************************************************************************

typedef GeometryData::IntegrationMethod IntegrationMethod;

BeamElement::BeamElement(IndexType NewId,GeometryType::Pointer pGeometry)
    : Element(NewId, pGeometry)
{
    //DO NOT ADD DOFS HERE!!!
    //THIS IS THE DEFAULT CONSTRUCTOR
}

BeamElement::BeamElement(IndexType NewId,GeometryType::Pointer pGeometry,  PropertiesType::Pointer pProperties)
    : Element(NewId, pGeometry, pProperties)
{
}

BeamElement::BeamElement(IndexType NewId, GeometryType::PointType::Pointer pNode1,
        GeometryType::PointType::Pointer pNode2, PropertiesType::Pointer pProperties)
: Element(NewId, GeometryType::Pointer(new Line3D2<GeometryType::PointType>(pNode1, pNode2)), pProperties)
{
}

Element::Pointer BeamElement::Create(IndexType NewId, NodesArrayType const& ThisNodes, PropertiesType::Pointer pProperties) const
{
    return Element::Pointer(new BeamElement(NewId, GetGeometry().Create(ThisNodes), pProperties));
}

Element::Pointer BeamElement::Create(IndexType NewId, GeometryType::Pointer pGeom, PropertiesType::Pointer pProperties) const
{
    return Element::Pointer(new BeamElement(NewId, pGeom, pProperties));
}

BeamElement::~BeamElement()
{
}

//************************************************************************************
//THIS IS THE INITIALIZATION OF THE ELEMENT (CALLED AT THE BEGIN OF EACH CALCULATION)
//************************************************************************************


void BeamElement::Initialize(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    const unsigned int number_of_nodes = GetGeometry().size();

    if (number_of_nodes != 2 && number_of_nodes != 3)
        KRATOS_ERROR << "BeamElement #" << Id() << " supports only 2 or 3 nodes, got " << number_of_nodes;

    if (mInitialDisp.size1() != number_of_nodes || mInitialDisp.size2() != 3)
        mInitialDisp.resize(number_of_nodes, 3, false);
    if (mInitialRot.size1() != number_of_nodes || mInitialRot.size2() != 3)
        mInitialRot.resize(number_of_nodes, 3, false);

    if (rCurrentProcessInfo[RESET_CONFIGURATION] == 0)
    {
        noalias(mInitialDisp) = ZeroMatrix(number_of_nodes, 3);
        noalias(mInitialRot) = ZeroMatrix(number_of_nodes, 3);
    }
    else // any non-zero value: stress-free reactivation in the current configuration
    {
        for ( unsigned int node = 0; node < number_of_nodes; ++node )
        {
            for ( unsigned int i = 0; i < 3; ++i )
            {
                mInitialDisp( node, i ) = GetGeometry()[node].GetSolutionStepValue( DISPLACEMENT )[i];
                mInitialRot( node, i ) = GetGeometry()[node].GetSolutionStepValue( ROTATION )[i];
            }
        }
    }

    mPreForces.resize(6*number_of_nodes, false);
    noalias(mPreForces) = ZeroVector(6*number_of_nodes);

    mCurrentForces.resize(6*number_of_nodes, false);
    noalias(mCurrentForces) = ZeroVector(6*number_of_nodes);

    CalculateSectionProperties();

    KRATOS_CATCH("")
}

void BeamElement::ResetConstitutiveLaw()
{
    KRATOS_TRY

    noalias(mCurrentForces) = mPreForces;

    KRATOS_CATCH( "" )
}


//************************************************************************************
//************************************************************************************

void BeamElement::InitializeSolutionStep(const ProcessInfo& CurrentProcessInfo)
{

}

//************************************************************************************
//************************************************************************************

void BeamElement::FinalizeSolutionStep(const ProcessInfo& CurrentProcessInfo)
{
}

//************************************************************************************
//************************************************************************************

void BeamElement::CalculateAll(MatrixType& rLeftHandSideMatrix,
                               VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo,
                               bool CalculateStiffnessMatrixFlag, bool CalculateResidualVectorFlag)
{
    KRATOS_TRY

    unsigned int dimension = GetGeometry().WorkingSpaceDimension();

    if (dimension != 3)
        KRATOS_ERROR << "BeamElement #" << Id() << " works only in 3D space";

    if (CalculateStiffnessMatrixFlag)
    {
        CalculateLHS(rLeftHandSideMatrix);
    }

    if (CalculateResidualVectorFlag)
    {
        CalculateRHS(rRightHandSideVector);
    }

    KRATOS_CATCH("")
}


//************************************************************************************
//************************************************************************************

void  BeamElement::CalculateRightHandSide(VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo)
{
    //calculation flags
    bool CalculateStiffnessMatrixFlag = false;
    bool CalculateResidualVectorFlag = true;
    MatrixType temp = Matrix();

    CalculateAll(temp, rRightHandSideVector, rCurrentProcessInfo, CalculateStiffnessMatrixFlag,  CalculateResidualVectorFlag);
}

//************************************************************************************
//************************************************************************************


void BeamElement::CalculateLocalSystem(MatrixType& rLeftHandSideMatrix,
                                       VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo)
{
    //calculation flags
    bool CalculateStiffnessMatrixFlag = true;
    bool CalculateResidualVectorFlag = true;
    CalculateAll(rLeftHandSideMatrix, rRightHandSideVector, rCurrentProcessInfo,
                 CalculateStiffnessMatrixFlag,CalculateResidualVectorFlag);
}

//************************************************************************************
//************************************************************************************

void BeamElement::EquationIdVector(EquationIdVectorType& rResult,
                                   const ProcessInfo& CurrentProcessInfo) const
{
    const unsigned int number_of_nodes = GetGeometry().size();

    if(rResult.size() != 6*number_of_nodes)
        rResult.resize(6*number_of_nodes, false);

    for (unsigned int i = 0; i < number_of_nodes; ++i)
    {
        rResult[6*i]   = GetGeometry()[i].GetDof(DISPLACEMENT_X).EquationId();
        rResult[6*i+1] = GetGeometry()[i].GetDof(DISPLACEMENT_Y).EquationId();
        rResult[6*i+2] = GetGeometry()[i].GetDof(DISPLACEMENT_Z).EquationId();
        rResult[6*i+3] = GetGeometry()[i].GetDof(ROTATION_X).EquationId();
        rResult[6*i+4] = GetGeometry()[i].GetDof(ROTATION_Y).EquationId();
        rResult[6*i+5] = GetGeometry()[i].GetDof(ROTATION_Z).EquationId();
    }
}

//************************************************************************************
//************************************************************************************

void BeamElement::GetDofList(DofsVectorType& ElementalDofList,
                             const ProcessInfo& CurrentProcessInfo) const
{
    ElementalDofList.resize(0);

    for (unsigned int i = 0; i < GetGeometry().size(); ++i)
    {
        ElementalDofList.push_back(GetGeometry()[i].pGetDof(DISPLACEMENT_X));
        ElementalDofList.push_back(GetGeometry()[i].pGetDof(DISPLACEMENT_Y));
        ElementalDofList.push_back(GetGeometry()[i].pGetDof(DISPLACEMENT_Z));
        ElementalDofList.push_back(GetGeometry()[i].pGetDof(ROTATION_X));
        ElementalDofList.push_back(GetGeometry()[i].pGetDof(ROTATION_Y));
        ElementalDofList.push_back(GetGeometry()[i].pGetDof(ROTATION_Z));
    }
}

//************************************************************************************
//************************************************************************************

void BeamElement::CalculateLHS(Matrix& rLeftHandSideMatrix)
{
    const unsigned int mat_size = 6*GetGeometry().size();

    Matrix LocalMatrix(mat_size, mat_size);
    Matrix Rotation(mat_size, mat_size);
    Matrix aux_matrix(mat_size, mat_size);

    if (rLeftHandSideMatrix.size1() != mat_size || rLeftHandSideMatrix.size2() != mat_size)
        rLeftHandSideMatrix.resize(mat_size, mat_size, false);

    // local stiffness including the optional rotational (torsional) foundation stiffness
    CalculateLocalMatrix(LocalMatrix, true);
    CalculateTransformationMatrix(Rotation);
    noalias(aux_matrix) = prod(Rotation, LocalMatrix);
    noalias(rLeftHandSideMatrix)= prod(aux_matrix, Matrix(trans(Rotation)));
}

//************************************************************************************
//************************************************************************************
void BeamElement::CalculateRHS(Vector& rRightHandSideVector)
{
    const unsigned int mat_size = 6*GetGeometry().size();

    Matrix Rotation(mat_size, mat_size);
    Matrix GlobalMatrix;
    Vector LocalBody;
    Vector CurrentDisplacement;

    if (rRightHandSideVector.size() != mat_size)
        rRightHandSideVector.resize(mat_size, false);

    // external (body) forces
    CalculateTransformationMatrix(Rotation);
    CalculateLocalBodyForce(LocalBody);
    noalias(rRightHandSideVector) = prod(Rotation, LocalBody);

    // internal forces
    GetCurrentDisplacementVector(CurrentDisplacement);
    CalculateLHS(GlobalMatrix);
    noalias(mCurrentForces) = prod(GlobalMatrix, CurrentDisplacement);

    noalias(rRightHandSideVector) -= mCurrentForces;
    noalias(rRightHandSideVector) += mPreForces;
}

//************************************************************************************
//************************************************************************************

void BeamElement::CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo)
{
    bool CalculateStiffnessMatrixFlag = true;
    bool CalculateResidualVectorFlag  = false;
    Vector temp = Vector();
    CalculateAll(rLeftHandSideMatrix, temp, rCurrentProcessInfo, CalculateStiffnessMatrixFlag, CalculateResidualVectorFlag);
}

//************************************************************************************
//************************************************************************************

void BeamElement::CalculateSectionProperties()
{
    KRATOS_TRY

    ReadSectionProperties(mArea, mInertia_x, mInertia_y, mInertia_z);

    // validate the reference geometry once at initialization (zero length, straightness,
    // middle node position); the geometry itself is recomputed wherever it is needed
    Matrix local_axes;
    Vector nodal_coordinates;
    double length;
    CalculateReferenceGeometry(local_axes, nodal_coordinates, length);

    KRATOS_CATCH( "" )
}

//************************************************************************************
//************************************************************************************

void BeamElement::ReadSectionProperties(double& rArea, double& rInertia_x, double& rInertia_y, double& rInertia_z) const
{
    KRATOS_TRY

    //************************************************************************************
    // Same inputs and meaning as the TimoshenkoBeamElement (properties):
    //   AREA       cross section area
    //   INERTIA_X  torsional constant J
    //   INERTIA_Y  moment of inertia about local y (bending in the local x-z plane)
    //   INERTIA_Z  moment of inertia about local z (bending in the local x-y plane)
    // (AREA_Y, AREA_Z are not used: no shear deformation in the Bernoulli beam)
    //
    // Legacy inputs, used only if the above are not given:
    //   area:    CROSS_AREA (properties) or AREA (element value)
    //   inertia: LOCAL_INERTIA / INERTIA matrix (properties or element value) with
    //            (0,0) = I_z, (1,1) = I_y, (0,1) = J
    //************************************************************************************

    // area
    if (GetProperties().Has(AREA))
        rArea = GetProperties()[AREA];
    else if (GetProperties().Has(CROSS_AREA))
        rArea = GetProperties()[CROSS_AREA];
    else if (Has(AREA))
        rArea = GetValue(AREA);
    else
        KRATOS_ERROR << "AREA not provided for the beam element " << Id();

    // inertia
    const bool has_x = GetProperties().Has(INERTIA_X);
    const bool has_y = GetProperties().Has(INERTIA_Y);
    const bool has_z = GetProperties().Has(INERTIA_Z);

    if (has_x || has_y || has_z)
    {
        if (!(has_x && has_y && has_z))
            KRATOS_ERROR << "INERTIA_X, INERTIA_Y and INERTIA_Z must all be provided for the beam element " << Id();

        rInertia_x = GetProperties()[INERTIA_X];
        rInertia_y = GetProperties()[INERTIA_Y];
        rInertia_z = GetProperties()[INERTIA_Z];
    }
    else
    {
        const Matrix* inertia = nullptr;
        if( GetProperties().Has(LOCAL_INERTIA) )
            inertia = &(GetProperties()[LOCAL_INERTIA]);
        else if( GetProperties().Has(INERTIA) )
            inertia = &(GetProperties()[INERTIA]);
        else if( Has(LOCAL_INERTIA) )
            inertia = &(GetValue(LOCAL_INERTIA));
        else if( Has(INERTIA) )
            inertia = &(GetValue(INERTIA));
        else
            KRATOS_ERROR << "INERTIA_X, INERTIA_Y, INERTIA_Z not provided for the beam element " << Id();

        if(inertia->size1() < 2 || inertia->size2() < 2)
            KRATOS_ERROR << "Error on BeamElement " << Id() << ", the inertia is not of expected size, true size = ("
                         << inertia->size1() << ", " << inertia->size2() << ")";

        rInertia_z = (*inertia)(0,0);
        rInertia_y = (*inertia)(1,1);
        rInertia_x = (*inertia)(0,1);
    }

    KRATOS_CATCH( "" )
}

//************************************************************************************
//************************************************************************************

void BeamElement::CalculateReferenceGeometry(Matrix& rLocalAxes, Vector& rNodalCoordinates, double& rLength) const
{
    KRATOS_TRY

    const unsigned int number_of_nodes = GetGeometry().size();

    //***************************************************************
    // reference geometry (the stress-free configuration)
    //***************************************************************
    std::vector<array_1d<double, 3> > X(number_of_nodes);
    for (unsigned int i = 0; i < number_of_nodes; ++i)
    {
        X[i][0] = GetGeometry()[i].X0() + mInitialDisp(i, 0);
        X[i][1] = GetGeometry()[i].Y0() + mInitialDisp(i, 1);
        X[i][2] = GetGeometry()[i].Z0() + mInitialDisp(i, 2);
    }

    // nodes 0 and 1 are the end nodes (Line3D2 and Line3D3), node 2 is the middle node
    array_1d<double, 3> axis = X[1] - X[0];
    rLength = norm_2(axis);

    if (rLength == 0.00)
        KRATOS_ERROR << "Zero length found in element #" << this->Id();

    axis /= rLength;

    //***************************************************************
    // local axes (columns = e1, e2, e3). Tolerance and atan2 instead of exact comparisons
    // with zero, so the axes of (nearly) vertical members do not depend on round-off.
    //***************************************************************
    const double nx = axis[0], ny = axis[1], nz = axis[2];
    const double theta = (std::sqrt(nx*nx + ny*ny) < 1.0e-10) ? 0.0 : std::atan2(ny, nx);

    if (rLocalAxes.size1() != 3 || rLocalAxes.size2() != 3)
        rLocalAxes.resize(3, 3, false);

    rLocalAxes(0, 0) = nx;  rLocalAxes(0, 1) = -std::sin(theta);  rLocalAxes(0, 2) = -nz*std::cos(theta);
    rLocalAxes(1, 0) = ny;  rLocalAxes(1, 1) =  std::cos(theta);  rLocalAxes(1, 2) = -nz*std::sin(theta);
    rLocalAxes(2, 0) = nz;  rLocalAxes(2, 1) =  0.0;              rLocalAxes(2, 2) =  nx*std::cos(theta) + ny*std::sin(theta);

    //***************************************************************
    // normalized axial positions t_i = s_i / L of the nodes, straightness check
    //***************************************************************
    if (rNodalCoordinates.size() != number_of_nodes)
        rNodalCoordinates.resize(number_of_nodes, false);

    for (unsigned int i = 0; i < number_of_nodes; ++i)
    {
        const array_1d<double, 3> d = X[i] - X[0];
        const double s = inner_prod(d, axis);
        const array_1d<double, 3> offset = d - s*axis;
        if (norm_2(offset) > 1.0e-6*rLength)
            KRATOS_ERROR << "BeamElement #" << Id() << " must be straight: node " << GetGeometry()[i].Id()
                         << " is " << norm_2(offset) << " off the element axis";
        rNodalCoordinates[i] = s / rLength;
    }

    if (number_of_nodes == 3 && (rNodalCoordinates[2] < 1.0e-3 || rNodalCoordinates[2] > 1.0 - 1.0e-3))
        KRATOS_ERROR << "BeamElement #" << Id() << ": the middle node must lie between the end nodes";

    KRATOS_CATCH( "" )
}

//************************************************************************************
//************************************************************************************

void BeamElement::CalculateInterpolationCoefficients(const Vector& rNodalCoordinates, Matrix& rHermite, Matrix& rLagrange) const
{
    KRATOS_TRY

    //***************************************************************
    // interpolation in the normalized coordinate t = s/L in [0, 1]
    // Hermite: dofs (w_i, dw/dt_i), degree 2n-1;  Lagrange: dofs u_i, degree n-1
    // Computed on the fly (cheap: one 2n x 2n and one n x n inversion)
    //***************************************************************
    const unsigned int number_of_nodes = GetGeometry().size();
    const unsigned int mh = 2*number_of_nodes;

    Matrix H(mh, mh);
    Matrix V(number_of_nodes, number_of_nodes);
    for (unsigned int i = 0; i < number_of_nodes; ++i)
    {
        const double ti = rNodalCoordinates[i];
        for (unsigned int k = 0; k < mh; ++k)
        {
            H(2*i, k)   = std::pow(ti, k);
            H(2*i+1, k) = (k == 0) ? 0.0 : k*std::pow(ti, k-1);
        }
        for (unsigned int k = 0; k < number_of_nodes; ++k)
            V(i, k) = std::pow(ti, k);
    }

    double det;
    if (rHermite.size1() != mh || rHermite.size2() != mh)
        rHermite.resize(mh, mh, false);
    MathUtils<double>::InvertMatrix(H, rHermite, det);

    if (rLagrange.size1() != number_of_nodes || rLagrange.size2() != number_of_nodes)
        rLagrange.resize(number_of_nodes, number_of_nodes, false);
    MathUtils<double>::InvertMatrix(V, rLagrange, det);

    KRATOS_CATCH( "" )
}

//************************************************************************************
//************************************************************************************

double BeamElement::EvaluatePolynomial(const Matrix& rCoefficients, const unsigned int Column,
                                       const double t, const unsigned int Derivative)
{
    double value = 0.0;
    for (unsigned int k = Derivative; k < rCoefficients.size1(); ++k)
    {
        double factor = 1.0;
        for (unsigned int j = 0; j < Derivative; ++j)
            factor *= static_cast<double>(k - j);
        value += rCoefficients(k, Column) * factor * std::pow(t, k - Derivative);
    }
    return value;
}

//************************************************************************************
//************************************************************************************

void BeamElement::CalculateShapeFunctions(const double t, const Matrix& rHermite, const Matrix& rLagrange,
        Vector& La, Vector& dLa, Vector& Hv, Vector& Hs, Vector& d2Hv, Vector& d2Hs) const
{
    // all derivatives are with respect to t = s/L
    const unsigned int number_of_nodes = GetGeometry().size();

    for (Vector* p : {&La, &dLa, &Hv, &Hs, &d2Hv, &d2Hs})
        if (p->size() != number_of_nodes)
            p->resize(number_of_nodes, false);

    for (unsigned int i = 0; i < number_of_nodes; ++i)
    {
        La[i]   = EvaluatePolynomial(rLagrange, i, t, 0);
        dLa[i]  = EvaluatePolynomial(rLagrange, i, t, 1);
        Hv[i]   = EvaluatePolynomial(rHermite, 2*i,   t, 0);
        Hs[i]   = EvaluatePolynomial(rHermite, 2*i+1, t, 0);
        d2Hv[i] = EvaluatePolynomial(rHermite, 2*i,   t, 2);
        d2Hs[i] = EvaluatePolynomial(rHermite, 2*i+1, t, 2);
    }
}

//************************************************************************************
//************************************************************************************

void BeamElement::CalculateLocalMatrix(Matrix& LocalMatrix, bool IncludeRotationalStiffness) const
{
    KRATOS_TRY

    const unsigned int number_of_nodes = GetGeometry().size();
    const unsigned int mat_size = 6*number_of_nodes;

    if(LocalMatrix.size1() != mat_size || LocalMatrix.size2() != mat_size)
        LocalMatrix.resize(mat_size, mat_size, false);
    noalias(LocalMatrix) = ZeroMatrix(mat_size, mat_size);

    const double Poisson = GetProperties()[POISSON_RATIO];
    const double Youngs  = GetProperties()[YOUNG_MODULUS];
    const double ShearModulus = Youngs /(2.0*(1.0 + Poisson));

    // generalized strains: [ du/dx, dtheta_x/dx, dtheta_y/dx = -w'', dtheta_z/dx = v'' ]
    Matrix D = ZeroMatrix(4, 4);
    D(0, 0) = mArea          * Youngs;        // EA
    D(1, 1) = mInertia_x     * ShearModulus;  // GJ
    D(2, 2) = mInertia_y     * Youngs;        // EI_y, bending in the x-z plane
    D(3, 3) = mInertia_z     * Youngs;        // EI_z, bending in the x-y plane

    double Kr = 0.0;
    if (IncludeRotationalStiffness && GetProperties().Has(ROTATIONAL_STIFFNESS))
        Kr = GetProperties()[ROTATIONAL_STIFFNESS];

    Matrix B(4, mat_size);
    Matrix DB(4, mat_size);
    Vector La, dLa, Hv, Hs, d2Hv, d2Hs;
    Matrix local_axes, hermite, lagrange;
    Vector nodal_coordinates;
    double length;
    CalculateReferenceGeometry(local_axes, nodal_coordinates, length);
    CalculateInterpolationCoefficients(nodal_coordinates, hermite, lagrange);

    const double L  = length;
    const double LL = length*length;

    const GeometryType::IntegrationPointsArrayType& integration_points =
                    GetGeometry().IntegrationPoints( GetIntegrationMethod() );

    for (unsigned int g = 0; g < integration_points.size(); ++g)
    {
        const double t = 0.5*(integration_points[g].X() + 1.0);
        const double weight = integration_points[g].Weight() * 0.5*L;

        CalculateShapeFunctions(t, hermite, lagrange, La, dLa, Hv, Hs, d2Hv, d2Hs);

        noalias(B) = ZeroMatrix(4, mat_size);
        for (unsigned int i = 0; i < number_of_nodes; ++i)
        {
            B(0, 6*i)   =  dLa[i] / L;      // axial strain
            B(1, 6*i+3) =  dLa[i] / L;      // twist
            B(2, 6*i+2) = -d2Hv[i] / LL;    // theta_y' = -w''
            B(2, 6*i+4) =  d2Hs[i] / L;     //   (w slope dof is -theta_y)
            B(3, 6*i+1) =  d2Hv[i] / LL;    // theta_z' =  v''
            B(3, 6*i+5) =  d2Hs[i] / L;     //   (v slope dof is  theta_z)
        }

        noalias(DB) = prod(D, B);
        noalias(LocalMatrix) += weight * prod(trans(B), DB);

        // distributed rotational (torsional) foundation: Kr * int theta_x^2 dx
        if (Kr != 0.0)
        {
            for (unsigned int i = 0; i < number_of_nodes; ++i)
                for (unsigned int j = 0; j < number_of_nodes; ++j)
                    LocalMatrix(6*i+3, 6*j+3) += weight * Kr * La[i] * La[j];
        }
    }

    KRATOS_CATCH("")
}

//*****************************************************************************
//*****************************************************************************
void BeamElement::CalculateTransformationMatrix(Matrix& Rotation) const
{
    KRATOS_TRY

    const unsigned int mat_size = 6*GetGeometry().size();

    if (Rotation.size1() != mat_size || Rotation.size2() != mat_size)
        Rotation.resize(mat_size, mat_size, false);
    noalias(Rotation) = ZeroMatrix(mat_size, mat_size);

    Matrix local_axes;
    Vector nodal_coordinates;
    double length;
    CalculateReferenceGeometry(local_axes, nodal_coordinates, length);

    // block diagonal, columns of every block = local axes (global = Rotation * local)
    for (unsigned int kk = 0; kk < mat_size; kk += 3)
        for (unsigned int i = 0; i < 3; ++i)
            for (unsigned int j = 0; j < 3; ++j)
                Rotation(i+kk, j+kk) = local_axes(i, j);

    KRATOS_CATCH("")
}

//************************************************************************************
//************************************************************************************
void BeamElement::CalculateDistributedLoad(const Matrix& rLocalAxes, array_1d<double, 3>& rLocalLoad) const
{
    // distributed load per unit length in local axes: A * (rho * g + b)
    array_1d<double, 3> q = ZeroVector(3);

    const double density = GetProperties().Has(DENSITY) ? GetProperties()[DENSITY] : 0.0;
    if (GetProperties().Has(GRAVITY))
        noalias(q) += density * GetProperties()[GRAVITY];
    if (GetProperties().Has(BODY_FORCE))
        noalias(q) += GetProperties()[BODY_FORCE];
    q *= mArea;

    noalias(rLocalLoad) = prod(trans(rLocalAxes), q);
}

//************************************************************************************
//************************************************************************************
void BeamElement::CalculateLocalBodyForce(Vector& rLocalBody) const
{
    KRATOS_TRY

    // consistent nodal loads: f = int N^T q dx, with the same interpolation as the stiffness
    const unsigned int number_of_nodes = GetGeometry().size();

    if (rLocalBody.size() != 6*number_of_nodes)
        rLocalBody.resize(6*number_of_nodes, false);
    noalias(rLocalBody) = ZeroVector(6*number_of_nodes);

    Matrix local_axes, hermite, lagrange;
    Vector nodal_coordinates;
    double length;
    CalculateReferenceGeometry(local_axes, nodal_coordinates, length);

    array_1d<double, 3> q;
    CalculateDistributedLoad(local_axes, q);

    if (norm_2(q) == 0.0)
        return;

    CalculateInterpolationCoefficients(nodal_coordinates, hermite, lagrange);

    const double L = length;
    Vector La, dLa, Hv, Hs, d2Hv, d2Hs;

    const GeometryType::IntegrationPointsArrayType& integration_points =
                    GetGeometry().IntegrationPoints( GetIntegrationMethod() );

    for (unsigned int g = 0; g < integration_points.size(); ++g)
    {
        const double t = 0.5*(integration_points[g].X() + 1.0);
        const double weight = integration_points[g].Weight() * 0.5*L;

        CalculateShapeFunctions(t, hermite, lagrange, La, dLa, Hv, Hs, d2Hv, d2Hs);

        for (unsigned int i = 0; i < number_of_nodes; ++i)
        {
            rLocalBody[6*i]   += weight * La[i] * q[0];
            rLocalBody[6*i+1] += weight * Hv[i] * q[1];
            rLocalBody[6*i+5] += weight * L * Hs[i] * q[1];
            rLocalBody[6*i+2] += weight * Hv[i] * q[2];
            rLocalBody[6*i+4] -= weight * L * Hs[i] * q[2];
        }
    }

    KRATOS_CATCH("")
}

//************************************************************************************
//************************************************************************************
void BeamElement::GetCurrentDisplacementVector(Vector& rDisplacement) const
{
    const unsigned int number_of_nodes = GetGeometry().size();

    if (rDisplacement.size() != 6*number_of_nodes)
        rDisplacement.resize(6*number_of_nodes, false);

    // generalized displacements relative to the stress-free state
    for (unsigned int i = 0; i < number_of_nodes; ++i)
    {
        const array_1d<double, 3>& disp = GetGeometry()[i].GetSolutionStepValue(DISPLACEMENT);
        const array_1d<double, 3>& rot  = GetGeometry()[i].GetSolutionStepValue(ROTATION);
        for (unsigned int j = 0; j < 3; ++j)
        {
            rDisplacement[6*i + j]     = disp[j] - mInitialDisp(i, j);
            rDisplacement[6*i + j + 3] = rot[j]  - mInitialRot(i, j);
        }
    }
}

//************************************************************************************
//************************************************************************************
void BeamElement::CalculateMassMatrix(MatrixType& rMassMatrix, const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    // lumped translational mass, m_i = rho * A * int N_i dx; no rotational inertia
    const unsigned int number_of_nodes = GetGeometry().size();
    const unsigned int mat_size = 6*number_of_nodes;

    if (rMassMatrix.size1() != mat_size || rMassMatrix.size2() != mat_size)
        rMassMatrix.resize(mat_size, mat_size, false);
    noalias(rMassMatrix) = ZeroMatrix(mat_size, mat_size);

    const double mass_per_length = mArea * GetProperties()[DENSITY];

    Vector La, dLa, Hv, Hs, d2Hv, d2Hs;
    Matrix local_axes, hermite, lagrange;
    Vector nodal_coordinates;
    double length;
    CalculateReferenceGeometry(local_axes, nodal_coordinates, length);
    CalculateInterpolationCoefficients(nodal_coordinates, hermite, lagrange);
    Vector lumped_mass = ZeroVector(number_of_nodes);

    const GeometryType::IntegrationPointsArrayType& integration_points =
                    GetGeometry().IntegrationPoints( GetIntegrationMethod() );

    for (unsigned int g = 0; g < integration_points.size(); ++g)
    {
        const double t = 0.5*(integration_points[g].X() + 1.0);
        const double weight = integration_points[g].Weight() * 0.5*length;
        CalculateShapeFunctions(t, hermite, lagrange, La, dLa, Hv, Hs, d2Hv, d2Hs);
        noalias(lumped_mass) += (weight * mass_per_length) * La;
    }

    for (unsigned int i = 0; i < number_of_nodes; ++i)
        for (unsigned int j = 0; j < 3; ++j)
            rMassMatrix(6*i + j, 6*i + j) = lumped_mass[i];

    KRATOS_CATCH("")
}

//************************************************************************************
//************************************************************************************
void BeamElement::CalculateDampingMatrix( MatrixType& rDampMatrix, const ProcessInfo& rCurrentProcessInfo )
{
    KRATOS_TRY

    const unsigned int mat_size = 6*GetGeometry().size();

    if ( rDampMatrix.size1() != mat_size || rDampMatrix.size2() != mat_size )
        rDampMatrix.resize( mat_size, mat_size, false );

    noalias( rDampMatrix ) = ZeroMatrix( mat_size, mat_size );

    Matrix StiffnessMatrix = ZeroMatrix( mat_size, mat_size );

    Vector RHS_Vector = ZeroVector( mat_size );

    //rayleigh damping
    CalculateAll( StiffnessMatrix, RHS_Vector, rCurrentProcessInfo, true, false );

    double alpha = 0.0, beta = 0.0;

    if(GetProperties().Has(RAYLEIGH_DAMPING_ALPHA))
    {
        alpha = GetProperties()[RAYLEIGH_DAMPING_ALPHA];
    }

    if(GetProperties().Has(RAYLEIGH_DAMPING_BETA))
    {
        beta = GetProperties()[RAYLEIGH_DAMPING_BETA];
    }

    CalculateMassMatrix( rDampMatrix, rCurrentProcessInfo );

    noalias( rDampMatrix ) = alpha * rDampMatrix + beta * StiffnessMatrix;

    KRATOS_CATCH( "" )
}

//************************************************************************************
//************************************************************************************
void BeamElement::GetValuesVector(Vector& values, int Step) const
{
    if(values.size() != GetGeometry().size()*6)
        values.resize(GetGeometry().size()*6, false);

    for (std::size_t i = 0; i < GetGeometry().size(); ++i)
    {
        values(6*i)   = GetGeometry()[i].GetSolutionStepValue(DISPLACEMENT_X, Step);
        values(6*i+1) = GetGeometry()[i].GetSolutionStepValue(DISPLACEMENT_Y, Step);
        values(6*i+2) = GetGeometry()[i].GetSolutionStepValue(DISPLACEMENT_Z, Step);
        values(6*i+3) = GetGeometry()[i].GetSolutionStepValue(ROTATION_X, Step);
        values(6*i+4) = GetGeometry()[i].GetSolutionStepValue(ROTATION_Y, Step);
        values(6*i+5) = GetGeometry()[i].GetSolutionStepValue(ROTATION_Z, Step);
    }
}

//************************************************************************************
//************************************************************************************
void BeamElement::GetFirstDerivativesVector(Vector& values, int Step) const
{
    if(values.size() != GetGeometry().size()*6)
        values.resize(GetGeometry().size()*6, false);

    for (std::size_t i = 0; i < GetGeometry().size(); ++i)
    {
        values(6*i)   = GetGeometry()[i].GetSolutionStepValue(DISPLACEMENT_DT_X, Step);
        values(6*i+1) = GetGeometry()[i].GetSolutionStepValue(DISPLACEMENT_DT_Y, Step);
        values(6*i+2) = GetGeometry()[i].GetSolutionStepValue(DISPLACEMENT_DT_Z, Step);
        values(6*i+3) = GetGeometry()[i].GetSolutionStepValue(ROTATION_DT_X, Step);
        values(6*i+4) = GetGeometry()[i].GetSolutionStepValue(ROTATION_DT_Y, Step);
        values(6*i+5) = GetGeometry()[i].GetSolutionStepValue(ROTATION_DT_Z, Step);
    }
}

//************************************************************************************
//************************************************************************************
void BeamElement::GetSecondDerivativesVector(Vector& values, int Step) const
{
    if(values.size() != GetGeometry().size()*6)
        values.resize(GetGeometry().size()*6, false);

    for (std::size_t i = 0; i < GetGeometry().size(); ++i)
    {
        values(6*i)   = GetGeometry()[i].GetSolutionStepValue(ACCELERATION_X, Step);
        values(6*i+1) = GetGeometry()[i].GetSolutionStepValue(ACCELERATION_Y, Step);
        values(6*i+2) = GetGeometry()[i].GetSolutionStepValue(ACCELERATION_Z, Step);
        values(6*i+3) = GetGeometry()[i].GetSolutionStepValue(ANGULAR_ACCELERATION_X, Step);
        values(6*i+4) = GetGeometry()[i].GetSolutionStepValue(ANGULAR_ACCELERATION_Y, Step);
        values(6*i+5) = GetGeometry()[i].GetSolutionStepValue(ANGULAR_ACCELERATION_Z, Step);
    }
}

//************************************************************************************
//************************************************************************************
void BeamElement::SetValuesOnIntegrationPoints( const Variable<Vector>& rVariable,
        const std::vector<Vector>& Output,
        const ProcessInfo& rCurrentProcessInfo)
{
    if (rVariable == PRESTRESS || rVariable == INSITU_STRESS)
    {
        const unsigned int mat_size = 6*GetGeometry().size();

        if (Output.size() == 0 || Output[0].size() != mat_size)
            KRATOS_ERROR << "BeamElement #" << Id() << ": " << rVariable.Name()
                         << " must be a vector of size " << mat_size << " (global nodal forces)";

        if (mPreForces.size() != mat_size)
            mPreForces.resize(mat_size, false);
        noalias(mPreForces) = Output[0];
    }
}

//************************************************************************************
//************************************************************************************
void BeamElement::CalculateSectionForces(std::vector<array_1d<double, 3> >& rForces,
        std::vector<array_1d<double, 3> >& rMoments, bool GlobalAxes) const
{
    KRATOS_TRY

    //************************************************************************************
    // Section forces by equilibrium of the part [0, s] of the element:
    //   P = K_beam u - f_body - f_pre      (local forces exerted by the nodes on the element)
    //   F(s) = -( sum_{s_i < s} P_i^F + q s )
    //   M(s) = -( sum_{s_i < s} [ P_i^M + (s_i - s) e1 x P_i^F ] - s^2/2 e1 x q )
    // This is exact for the Bernoulli beam under the uniform body load, for both 2 and 3 nodes.
    // The rotational foundation is treated as a support (not part of K_beam), so the torque is
    // the torque carried by the section.
    //************************************************************************************

    const unsigned int number_of_nodes = GetGeometry().size();
    const unsigned int mat_size = 6*number_of_nodes;

    Matrix LocalMatrix, Rotation;
    Vector GlobalDisplacement, LocalBody;
    CalculateLocalMatrix(LocalMatrix, false);
    CalculateTransformationMatrix(Rotation);
    GetCurrentDisplacementVector(GlobalDisplacement);
    CalculateLocalBodyForce(LocalBody);

    Vector GlobalPreForces = ZeroVector(mat_size);
    if (mPreForces.size() == mat_size)
        noalias(GlobalPreForces) = mPreForces;

    const Vector LocalDisplacement = prod(trans(Rotation), GlobalDisplacement);
    const Vector LocalPreForces = prod(trans(Rotation), GlobalPreForces);
    Vector P = prod(LocalMatrix, LocalDisplacement);
    noalias(P) -= LocalBody;
    noalias(P) -= LocalPreForces;

    Matrix local_axes;
    Vector nodal_coordinates;
    double length;
    CalculateReferenceGeometry(local_axes, nodal_coordinates, length);

    array_1d<double, 3> q;
    CalculateDistributedLoad(local_axes, q);

    const GeometryType::IntegrationPointsArrayType& integration_points =
                    GetGeometry().IntegrationPoints( GetIntegrationMethod() );

    if (rForces.size() != integration_points.size())
        rForces.resize(integration_points.size());
    if (rMoments.size() != integration_points.size())
        rMoments.resize(integration_points.size());

    for (unsigned int g = 0; g < integration_points.size(); ++g)
    {
        const double s = 0.5*(integration_points[g].X() + 1.0) * length;

        // resultant of the loads acting on [0, s], moments about the section centroid
        array_1d<double, 3> F = s * q;
        array_1d<double, 3> M;
        M[0] = 0.0;
        M[1] =  0.5*s*s*q[2];    // -s^2/2 * (e1 x q), e1 x q = (0, -q_z, q_y)
        M[2] = -0.5*s*s*q[1];

        for (unsigned int i = 0; i < number_of_nodes; ++i)
        {
            const double si = nodal_coordinates[i] * length;
            if (si < s)
            {
                const double arm = si - s;
                F[0] += P[6*i];
                F[1] += P[6*i+1];
                F[2] += P[6*i+2];
                M[0] += P[6*i+3];
                M[1] += P[6*i+4] - arm*P[6*i+2];   // (arm e1) x F = (0, -arm F_z, arm F_y)
                M[2] += P[6*i+5] + arm*P[6*i+1];
            }
        }

        // section resultants on the face with outward normal +x (N > 0: tension)
        F *= -1.0;
        M *= -1.0;

        if (GlobalAxes)
        {
            noalias(rForces[g])  = prod(local_axes, F);
            noalias(rMoments[g]) = prod(local_axes, M);
        }
        else
        {
            noalias(rForces[g])  = F;
            noalias(rMoments[g]) = M;
        }
    }

    KRATOS_CATCH("")
}

//************************************************************************************
//************************************************************************************
void BeamElement::CalculateOnIntegrationPoints( const Variable<double>& rVariable,
        std::vector<double>& Output,
        const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    const GeometryType::IntegrationPointsArrayType& integration_points =
                    GetGeometry().IntegrationPoints( GetIntegrationMethod() );

    if(Output.size() != integration_points.size())
        Output.resize(integration_points.size());

    if (rVariable == NORMAL_FORCE || rVariable == AXIAL_FORCE || rVariable == BENDING_MOMENT)
    {
        std::vector<array_1d<double, 3> > forces, moments;
        CalculateSectionForces(forces, moments, false);

        for (std::size_t i = 0; i < integration_points.size(); ++i)
        {
            if (rVariable == BENDING_MOMENT)
                Output[i] = std::sqrt(moments[i][1]*moments[i][1] + moments[i][2]*moments[i][2]);
            else
                Output[i] = forces[i][0];   // N (tension positive); normal = axial force in a linear element
        }
    }
    else
    {
        for (std::size_t i = 0; i < integration_points.size(); ++i)
            Output[i] = 0.0;
    }

    KRATOS_CATCH("")
}

//************************************************************************************
//************************************************************************************
void BeamElement::CalculateOnIntegrationPoints( const Variable<array_1d<double,3> >& rVariable,
        std::vector< array_1d<double,3> >& Output,
        const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    const GeometryType::IntegrationPointsArrayType& integration_points =
                    GetGeometry().IntegrationPoints( GetIntegrationMethod() );

    if(Output.size() != integration_points.size())
        Output.resize(integration_points.size());

    if (rVariable == FORCE || rVariable == MOMENT)
    {
        std::vector<array_1d<double, 3> > forces, moments;
        CalculateSectionForces(forces, moments, true);   // global axes

        for (std::size_t i = 0; i < integration_points.size(); ++i)
            noalias(Output[i]) = (rVariable == FORCE) ? forces[i] : moments[i];
    }
    else
    {
        for(std::size_t i = 0; i < integration_points.size(); ++i)
            noalias(Output[i]) = ZeroVector(3);
    }

    KRATOS_CATCH("")
}

//************************************************************************************
//************************************************************************************
void BeamElement::CalculateOnIntegrationPoints( const Variable<Vector>& rVariable,
        std::vector<Vector>& Output,
        const ProcessInfo& rCurrentProcessInfo)
{
    const unsigned int mat_size = 6*GetGeometry().size();

    if (rVariable == STRESSES)
    {
        if (Output.size() != 1)
            Output.resize(1);

        Output[0].resize(mat_size, false);
        noalias(Output[0]) = mCurrentForces;
    }
    else if (rVariable == INSITU_STRESS || rVariable == PRESTRESS )
    {
        if (Output.size() != 1)
            Output.resize(1);

        Output[0].resize(mat_size, false);
        noalias(Output[0]) = mPreForces;
    }
}

IntegrationMethod  BeamElement::GetIntegrationMethod() const
{
    // exact integration of the stiffness: cubic Hermite needs 2 points, quintic Hermite 4 points.
    // GI_GAUSS_3 is kept for the 2-node element so the output points are unchanged.
    return (GetGeometry().size() == 3) ? IntegrationMethod::GI_GAUSS_4 : IntegrationMethod::GI_GAUSS_3;
}

/**
 * This function provides the place to perform checks on the completeness of the input.
 * It is designed to be called only once (or anyway, not often) typically at the beginning
 * of the calculations, so to verify that nothing is missing from the input
 * or that no common error is found.
 * @param rCurrentProcessInfo
 */
int  BeamElement::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const unsigned int number_of_nodes = GetGeometry().size();

    if (number_of_nodes != 2 && number_of_nodes != 3)
        KRATOS_ERROR << "BeamElement #" << Id() << " supports only 2 or 3 nodes, got " << number_of_nodes;

    if (GetGeometry().WorkingSpaceDimension() != 3)
        KRATOS_ERROR << "BeamElement #" << Id() << " works only in 3D space";

    //verify that the dofs exist
    for(unsigned int i = 0; i < number_of_nodes; i++)
    {
        const auto& r_node = this->GetGeometry()[i];
        if(r_node.SolutionStepsDataHas(DISPLACEMENT) == false)
            KRATOS_ERROR << "missing variable DISPLACEMENT on node " << r_node.Id();
        if(r_node.SolutionStepsDataHas(ROTATION) == false)
            KRATOS_ERROR << "missing variable ROTATION on node " << r_node.Id();
        if(r_node.HasDofFor(DISPLACEMENT_X) == false || r_node.HasDofFor(DISPLACEMENT_Y) == false || r_node.HasDofFor(DISPLACEMENT_Z) == false)
            KRATOS_ERROR << "missing one of the dofs for the variable DISPLACEMENT on node " << r_node.Id();
        if(r_node.HasDofFor(ROTATION_X) == false || r_node.HasDofFor(ROTATION_Y) == false || r_node.HasDofFor(ROTATION_Z) == false)
            KRATOS_ERROR << "missing one of the dofs for the variable ROTATION on node " << r_node.Id();
    }

    //material
    if (GetProperties().Has(YOUNG_MODULUS) == false || GetProperties()[YOUNG_MODULUS] <= 0.0)
        KRATOS_ERROR << "YOUNG_MODULUS not provided or not positive for the beam element " << Id();
    if (GetProperties().Has(POISSON_RATIO) == false)
        KRATOS_ERROR << "POISSON_RATIO not provided for the beam element " << Id();

    //section properties (same inputs as TimoshenkoBeamElement, legacy inputs as fallback)
    double area, inertia_x, inertia_y, inertia_z;
    ReadSectionProperties(area, inertia_x, inertia_y, inertia_z);
    if (area <= 0.0)
        KRATOS_ERROR << "AREA must be positive for the beam element " << Id();
    if (inertia_x <= 0.0 || inertia_y <= 0.0 || inertia_z <= 0.0)
    {
        KRATOS_WATCH(inertia_x)
        KRATOS_WATCH(inertia_y)
        KRATOS_WATCH(inertia_z)
        KRATOS_ERROR << "INERTIA_X, INERTIA_Y, INERTIA_Z must be positive for the beam element " << Id();
    }

    //Verify that the body force is defined
    if (this->GetProperties().Has(BODY_FORCE) == false)
        KRATOS_ERROR << "BODY_FORCE not provided for property " << this->GetProperties().Id();

    //geometry: non-zero length, 3-node element straight with the middle node between the ends
    const array_1d<double, 3> X0 = GetGeometry()[0].GetInitialPosition().Coordinates();
    array_1d<double, 3> axis = GetGeometry()[1].GetInitialPosition().Coordinates() - X0;
    const double length = norm_2(axis);
    if (length == 0.0)
        KRATOS_ERROR << "Zero length found in element #" << Id();
    axis /= length;

    if (number_of_nodes == 3)
    {
        const array_1d<double, 3> d = GetGeometry()[2].GetInitialPosition().Coordinates() - X0;
        const double s = inner_prod(d, axis);
        const array_1d<double, 3> offset = d - s*axis;
        if (norm_2(offset) > 1.0e-6*length)
            KRATOS_ERROR << "BeamElement #" << Id() << " must be straight: the middle node is "
                         << norm_2(offset) << " off the element axis";
        if (s <= 1.0e-3*length || s >= (1.0 - 1.0e-3)*length)
            KRATOS_ERROR << "BeamElement #" << Id() << ": the middle node must lie between the end nodes";
    }

    return 0;

    KRATOS_CATCH("");
}

} // Namespace Kratos
