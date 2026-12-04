
/* *********************************************************
*
*   Project Name:        KratosStructuralApplication
*   Last Modified by:    $Author: nelson, hbui $
*   Date:                $Date: 14/3/2021 $
*
*   Euler-Bernoulli beam element, 2-node and 3-node (two straight segments, may be curved).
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

        mPreForces.resize(6*number_of_nodes, false);
        noalias(mPreForces) = ZeroVector(6*number_of_nodes);

        mCurrentForces.resize(6*number_of_nodes, false);
        noalias(mCurrentForces) = ZeroVector(6*number_of_nodes);

        CalculateSectionProperties();
    }
    else if (rCurrentProcessInfo[RESET_CONFIGURATION] == 1) // stress-free reactivation in the current configuration
    {
        for ( unsigned int node = 0; node < number_of_nodes; ++node )
        {
            for ( unsigned int i = 0; i < 3; ++i )
            {
                mInitialDisp( node, i ) = GetGeometry()[node].GetSolutionStepValue( DISPLACEMENT )[i];
                mInitialRot( node, i ) = GetGeometry()[node].GetSolutionStepValue( ROTATION )[i];
            }
        }

        noalias(mPreForces) = mCurrentForces;
    }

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

void BeamElement::GetDofList(DofsVectorType& ElementalDofList,const ProcessInfo&
                             CurrentProcessInfo) const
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
    // global stiffness including the optional rotational (torsional) foundation stiffness
    CalculateGlobalStiffness(rLeftHandSideMatrix, true);
}


//************************************************************************************
//************************************************************************************
void BeamElement::CalculateRHS(Vector& rRightHandSideVector)
{
    const unsigned int mat_size = 6*GetGeometry().size();

    if (rRightHandSideVector.size() != mat_size)
        rRightHandSideVector.resize(mat_size, false);

    // external (body) forces
    CalculateGlobalBodyForce(rRightHandSideVector);

    // internal forces
    Matrix GlobalMatrix;
    Vector CurrentDisplacement;
    GetCurrentDisplacementVector(CurrentDisplacement);
    CalculateGlobalStiffness(GlobalMatrix, true);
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

    // validate the reference geometry once at initialization (zero-length segments);
    // the geometry itself is recomputed wherever it is needed
    std::vector<array_1d<double, 3> > X;
    GetReferencePositions(X);

    Matrix local_axes;
    double length;
    for (unsigned int k = 0; k < NumberOfSegments(); ++k)
    {
        unsigned int a, b;
        GetSegmentNodes(k, a, b);
        CalculateSegmentGeometry(X[a], X[b], local_axes, length);
    }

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

void BeamElement::GetReferencePositions(std::vector<array_1d<double, 3> >& rX) const
{
    // reference (stress-free) positions: X0 + mInitialDisp
    const unsigned int number_of_nodes = GetGeometry().size();
    const bool has_initial_disp = (mInitialDisp.size1() == number_of_nodes && mInitialDisp.size2() == 3);

    rX.resize(number_of_nodes);
    for (unsigned int i = 0; i < number_of_nodes; ++i)
    {
        rX[i][0] = GetGeometry()[i].X0() + (has_initial_disp ? mInitialDisp(i, 0) : 0.0);
        rX[i][1] = GetGeometry()[i].Y0() + (has_initial_disp ? mInitialDisp(i, 1) : 0.0);
        rX[i][2] = GetGeometry()[i].Z0() + (has_initial_disp ? mInitialDisp(i, 2) : 0.0);
    }
}

//************************************************************************************
//************************************************************************************

void BeamElement::GetSegmentNodes(const unsigned int Segment, unsigned int& rNodeA, unsigned int& rNodeB) const
{
    // Line3D2: one segment 0 -> 1
    // Line3D3: two segments 0 -> 2 (middle node) and 2 -> 1
    if (GetGeometry().size() == 2)
    {
        rNodeA = 0; rNodeB = 1;
    }
    else if (Segment == 0)
    {
        rNodeA = 0; rNodeB = 2;
    }
    else
    {
        rNodeA = 2; rNodeB = 1;
    }
}

//************************************************************************************
//************************************************************************************

void BeamElement::CalculateSegmentGeometry(const array_1d<double, 3>& rXa, const array_1d<double, 3>& rXb,
        Matrix& rLocalAxes, double& rLength) const
{
    KRATOS_TRY

    array_1d<double, 3> axis = rXb - rXa;
    rLength = norm_2(axis);

    if (rLength == 0.00)
        KRATOS_ERROR << "Zero length segment found in element #" << this->Id();

    axis /= rLength;

    // local axes (columns = e1, e2, e3). Tolerance and atan2 instead of exact comparisons
    // with zero, so the axes of (nearly) vertical segments do not depend on round-off.
    const double nx = axis[0], ny = axis[1], nz = axis[2];
    const double theta = (std::sqrt(nx*nx + ny*ny) < 1.0e-10) ? 0.0 : std::atan2(ny, nx);

    if (rLocalAxes.size1() != 3 || rLocalAxes.size2() != 3)
        rLocalAxes.resize(3, 3, false);

    rLocalAxes(0, 0) = nx;  rLocalAxes(0, 1) = -std::sin(theta);  rLocalAxes(0, 2) = -nz*std::cos(theta);
    rLocalAxes(1, 0) = ny;  rLocalAxes(1, 1) =  std::cos(theta);  rLocalAxes(1, 2) = -nz*std::sin(theta);
    rLocalAxes(2, 0) = nz;  rLocalAxes(2, 1) =  0.0;              rLocalAxes(2, 2) =  nx*std::cos(theta) + ny*std::sin(theta);

    KRATOS_CATCH( "" )
}

//************************************************************************************
//************************************************************************************

void BeamElement::CalculateSegmentLocalStiffness(const double L, bool IncludeRotationalStiffness, Matrix& rK) const
{
    KRATOS_TRY

    // exact stiffness of a straight prismatic Euler-Bernoulli segment (cubic Hermite bending)
    // local dofs: node a (0..5), node b (6..11), each (u, v, w, theta_x, theta_y, theta_z)
    if (rK.size1() != 12 || rK.size2() != 12)
        rK.resize(12, 12, false);
    noalias(rK) = ZeroMatrix(12, 12);

    const double Poisson = GetProperties()[POISSON_RATIO];
    const double Youngs  = GetProperties()[YOUNG_MODULUS];
    const double ShearModulus = Youngs /(2.0*(1.0 + Poisson));

    const double EA  = mArea      * Youngs;
    const double GJ  = mInertia_x * ShearModulus;
    const double EIy = mInertia_y * Youngs;     // bending in the x-z plane (w, theta_y = -w')
    const double EIz = mInertia_z * Youngs;     // bending in the x-y plane (v, theta_z =  v')

    const double LL = L*L, LLL = L*L*L;

    auto set = [&rK](unsigned int i, unsigned int j, double value) { rK(i, j) = value; rK(j, i) = value; };

    // axial
    set(0, 0,  EA/L);  set(6, 6, EA/L);  set(0, 6, -EA/L);

    // torsion
    set(3, 3,  GJ/L);  set(9, 9, GJ/L);  set(3, 9, -GJ/L);

    // bending in the x-y plane: dofs v_a(1), theta_z_a(5), v_b(7), theta_z_b(11)
    set(1, 1,   12*EIz/LLL);  set(1, 5,   6*EIz/LL);  set(1, 7, -12*EIz/LLL);  set(1, 11,  6*EIz/LL);
    set(5, 5,    4*EIz/L);    set(5, 7,  -6*EIz/LL);  set(5, 11,  2*EIz/L);
    set(7, 7,   12*EIz/LLL);  set(7, 11, -6*EIz/LL);
    set(11, 11,  4*EIz/L);

    // bending in the x-z plane: dofs w_a(2), theta_y_a(4), w_b(8), theta_y_b(10)
    set(2, 2,   12*EIy/LLL);  set(2, 4,  -6*EIy/LL);  set(2, 8, -12*EIy/LLL);  set(2, 10, -6*EIy/LL);
    set(4, 4,    4*EIy/L);    set(4, 8,   6*EIy/LL);  set(4, 10,  2*EIy/L);
    set(8, 8,   12*EIy/LLL);  set(8, 10,  6*EIy/LL);
    set(10, 10,  4*EIy/L);

    // distributed rotational (torsional) foundation: Kr * int theta_x^2 dx, linear theta_x
    if (IncludeRotationalStiffness && GetProperties().Has(ROTATIONAL_STIFFNESS))
    {
        const double Kr = GetProperties()[ROTATIONAL_STIFFNESS];
        rK(3, 3) += Kr*L/3.0;  rK(9, 9) += Kr*L/3.0;
        rK(3, 9) += Kr*L/6.0;  rK(9, 3) += Kr*L/6.0;
    }

    KRATOS_CATCH("")
}

//************************************************************************************
//************************************************************************************

void BeamElement::CalculateSegmentLocalLoad(const double L, const array_1d<double, 3>& rLocalLoad, Vector& rF) const
{
    // consistent nodal loads of a uniform load per unit length (local axes) on a segment
    if (rF.size() != 12)
        rF.resize(12, false);
    noalias(rF) = ZeroVector(12);

    const double qx = rLocalLoad[0], qy = rLocalLoad[1], qz = rLocalLoad[2];
    const double LL = L*L;

    rF[0] = rF[6] = qx*L/2.0;                       // axial
    rF[1] = rF[7] = qy*L/2.0;                       // v
    rF[5]  =  qy*LL/12.0;   rF[11] = -qy*LL/12.0;   // theta_z = v'
    rF[2] = rF[8] = qz*L/2.0;                       // w
    rF[4]  = -qz*LL/12.0;   rF[10] =  qz*LL/12.0;   // theta_y = -w'
}

//************************************************************************************
//************************************************************************************

void BeamElement::CalculateGlobalStiffness(Matrix& rK, bool IncludeRotationalStiffness) const
{
    KRATOS_TRY

    const unsigned int mat_size = 6*GetGeometry().size();

    if (rK.size1() != mat_size || rK.size2() != mat_size)
        rK.resize(mat_size, mat_size, false);
    noalias(rK) = ZeroMatrix(mat_size, mat_size);

    std::vector<array_1d<double, 3> > X;
    GetReferencePositions(X);

    Matrix local_axes, K_local, R(12, 12), aux(12, 12), K_segment(12, 12);
    double L;

    for (unsigned int k = 0; k < NumberOfSegments(); ++k)
    {
        unsigned int a, b;
        GetSegmentNodes(k, a, b);
        CalculateSegmentGeometry(X[a], X[b], local_axes, L);
        CalculateSegmentLocalStiffness(L, IncludeRotationalStiffness, K_local);

        // K_segment = R K_local R^T, R = blockdiag(axes, axes, axes, axes)
        noalias(R) = ZeroMatrix(12, 12);
        for (unsigned int kk = 0; kk < 12; kk += 3)
            for (unsigned int i = 0; i < 3; ++i)
                for (unsigned int j = 0; j < 3; ++j)
                    R(kk + i, kk + j) = local_axes(i, j);
        noalias(aux) = prod(R, K_local);
        noalias(K_segment) = prod(aux, trans(R));

        // assemble into the element dofs
        const unsigned int index[2] = { 6*a, 6*b };
        for (unsigned int I = 0; I < 2; ++I)
            for (unsigned int J = 0; J < 2; ++J)
                for (unsigned int i = 0; i < 6; ++i)
                    for (unsigned int j = 0; j < 6; ++j)
                        rK(index[I] + i, index[J] + j) += K_segment(6*I + i, 6*J + j);
    }

    KRATOS_CATCH("")
}

//************************************************************************************
//************************************************************************************

void BeamElement::CalculateDistributedLoad(array_1d<double, 3>& rGlobalLoad) const
{
    // distributed load per unit length in global axes: A * (rho * g + b)
    noalias(rGlobalLoad) = ZeroVector(3);

    const double density = GetProperties().Has(DENSITY) ? GetProperties()[DENSITY] : 0.0;
    if (GetProperties().Has(GRAVITY))
        noalias(rGlobalLoad) += density * GetProperties()[GRAVITY];
    if (GetProperties().Has(BODY_FORCE))
        noalias(rGlobalLoad) += GetProperties()[BODY_FORCE];
    rGlobalLoad *= mArea;
}

//************************************************************************************
//************************************************************************************

void BeamElement::CalculateGlobalBodyForce(Vector& rGlobalBody) const
{
    KRATOS_TRY

    const unsigned int mat_size = 6*GetGeometry().size();

    if (rGlobalBody.size() != mat_size)
        rGlobalBody.resize(mat_size, false);
    noalias(rGlobalBody) = ZeroVector(mat_size);

    array_1d<double, 3> q;
    CalculateDistributedLoad(q);

    if (norm_2(q) == 0.0)
        return;

    std::vector<array_1d<double, 3> > X;
    GetReferencePositions(X);

    Matrix local_axes;
    Vector f_local;
    double L;

    for (unsigned int k = 0; k < NumberOfSegments(); ++k)
    {
        unsigned int a, b;
        GetSegmentNodes(k, a, b);
        CalculateSegmentGeometry(X[a], X[b], local_axes, L);

        const array_1d<double, 3> q_local = prod(trans(local_axes), q);
        CalculateSegmentLocalLoad(L, q_local, f_local);

        // rotate every 3-block to global axes and assemble
        const unsigned int index[2] = { 6*a, 6*b };
        for (unsigned int I = 0; I < 2; ++I)
            for (unsigned int block = 0; block < 2; ++block)
                for (unsigned int i = 0; i < 3; ++i)
                    for (unsigned int j = 0; j < 3; ++j)
                        rGlobalBody[index[I] + 3*block + i] += local_axes(i, j) * f_local[6*I + 3*block + j];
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

    // lumped translational mass, half of every segment's mass rho*A*L to each of its nodes;
    // no rotational inertia
    const unsigned int mat_size = 6*GetGeometry().size();

    if (rMassMatrix.size1() != mat_size || rMassMatrix.size2() != mat_size)
        rMassMatrix.resize(mat_size, mat_size, false);
    noalias(rMassMatrix) = ZeroMatrix(mat_size, mat_size);

    const double mass_per_length = mArea * GetProperties()[DENSITY];

    std::vector<array_1d<double, 3> > X;
    GetReferencePositions(X);

    Matrix local_axes;
    double L;

    for (unsigned int k = 0; k < NumberOfSegments(); ++k)
    {
        unsigned int a, b;
        GetSegmentNodes(k, a, b);
        CalculateSegmentGeometry(X[a], X[b], local_axes, L);

        const double nodal_mass = 0.5 * mass_per_length * L;
        for (unsigned int j = 0; j < 3; ++j)
        {
            rMassMatrix(6*a + j, 6*a + j) += nodal_mass;
            rMassMatrix(6*b + j, 6*b + j) += nodal_mass;
        }
    }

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
    // Section forces by equilibrium of the part of the element between node 0 and the section,
    // in global coordinates (valid for the kinked two-segment 3-node element):
    //   P = K_beam u - f_body - f_pre        (global forces exerted by the nodes on the element)
    //   F(X) = -( sum_{nodes before X} P_i^F + q * l )
    //   M(X) = -( sum_{nodes before X} [ P_i^M + (X_i - X) x P_i^F ] + sum_pieces (c - X) x q l )
    // l = path length from node 0 to X, pieces = straight parts of that path with centroids c.
    // The result is the resultant on the section face whose outward normal is the local +x axis
    // (N > 0: tension). This is exact for the beam under the uniform body load.
    // The rotational foundation is treated as a support (not part of K_beam), so the torque is
    // the torque carried by the section.
    //************************************************************************************

    const unsigned int number_of_nodes = GetGeometry().size();
    const unsigned int mat_size = 6*number_of_nodes;

    Matrix K;
    Vector u, f_body;
    CalculateGlobalStiffness(K, false);
    GetCurrentDisplacementVector(u);
    CalculateGlobalBodyForce(f_body);

    Vector P = prod(K, u);
    noalias(P) -= f_body;
    if (mPreForces.size() == mat_size)
        noalias(P) -= mPreForces;

    array_1d<double, 3> q;
    CalculateDistributedLoad(q);

    std::vector<array_1d<double, 3> > X;
    GetReferencePositions(X);

    auto cross = [](const array_1d<double, 3>& a, const array_1d<double, 3>& b)
    {
        array_1d<double, 3> c;
        c[0] = a[1]*b[2] - a[2]*b[1];
        c[1] = a[2]*b[0] - a[0]*b[2];
        c[2] = a[0]*b[1] - a[1]*b[0];
        return c;
    };

    const GeometryType::IntegrationPointsArrayType& integration_points =
                    GetGeometry().IntegrationPoints( GetIntegrationMethod() );

    if (rForces.size() != integration_points.size())
        rForces.resize(integration_points.size());
    if (rMoments.size() != integration_points.size())
        rMoments.resize(integration_points.size());

    Matrix local_axes;
    double L;
    array_1d<double, 3> Xp, F, M, Fi, arm, p0, p1;

    for (unsigned int g = 0; g < integration_points.size(); ++g)
    {
        // segment containing the point and position along it:
        // 2 nodes: xi in [-1, 1] -> segment 0;  3 nodes: xi < 0 -> segment 0 (0 -> 2), xi > 0 -> segment 1 (2 -> 1)
        const double xi = integration_points[g].X();
        unsigned int k;
        double tau;
        if (number_of_nodes == 2)  { k = 0; tau = 0.5*(xi + 1.0); }
        else if (xi < 0.0)         { k = 0; tau = xi + 1.0; }
        else                       { k = 1; tau = xi; }

        unsigned int a, b;
        GetSegmentNodes(k, a, b);
        CalculateSegmentGeometry(X[a], X[b], local_axes, L);
        noalias(Xp) = X[a] + tau*(X[b] - X[a]);

        noalias(F) = ZeroVector(3);
        noalias(M) = ZeroVector(3);

        // nodal forces of the nodes between node 0 and the section
        for (unsigned int i = 0; i < number_of_nodes; ++i)
        {
            const bool before = (i == 0) || (number_of_nodes == 3 && k == 1 && i == 2);
            if (!before)
                continue;
            for (unsigned int j = 0; j < 3; ++j)
                Fi[j] = P[6*i + j];
            noalias(arm) = X[i] - Xp;
            noalias(F) += Fi;
            noalias(M) += cross(arm, Fi);
            for (unsigned int j = 0; j < 3; ++j)
                M[j] += P[6*i + 3 + j];
        }

        // distributed load on the path from node 0 to the section
        for (unsigned int piece = 0; piece <= k; ++piece)
        {
            unsigned int pa, pb;
            GetSegmentNodes(piece, pa, pb);
            noalias(p0) = X[pa];
            noalias(p1) = (piece == k) ? Xp : X[pb];
            const double l = norm_2(p1 - p0);
            const array_1d<double, 3> load = l*q;
            noalias(F) += load;
            noalias(M) += cross(0.5*(p0 + p1) - Xp, load);
        }

        // section resultants on the face with outward normal +x
        F *= -1.0;
        M *= -1.0;

        if (GlobalAxes)
        {
            noalias(rForces[g])  = F;
            noalias(rMoments[g]) = M;
        }
        else
        {
            noalias(rForces[g])  = prod(trans(local_axes), F);
            noalias(rMoments[g]) = prod(trans(local_axes), M);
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
    else if (rVariable == YOUNG_MODULUS)
    {
        for (std::size_t i = 0; i < integration_points.size(); ++i)
            Output[i] = GetProperties()[YOUNG_MODULUS];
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
    else if(rVariable == INTEGRATION_POINT_GLOBAL_IN_REFERENCE_CONFIGURATION)
    {
        Vector N( this->GetGeometry().size() );

        for(std::size_t point = 0; point < integration_points.size(); ++point)
        {
            this->GetGeometry().ShapeFunctionsValues( N, integration_points[point] );

            noalias( Output[point] ) = ZeroVector(3);
            for(std::size_t i = 0 ; i < this->GetGeometry().size() ; ++i)
                noalias( Output[point] ) += N[i] * this->GetGeometry()[i].GetInitialPosition();
        }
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
    // output points only (the stiffness is integrated in closed form). 3 points for 2 nodes;
    // 4 points for 3 nodes, so that no point falls on the middle node where the segments meet.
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
        KRATOS_ERROR << "INERTIA_X, INERTIA_Y, INERTIA_Z must be positive for the beam element " << Id();

    //Verify that the body force is defined
    if (this->GetProperties().Has(BODY_FORCE) == false)
        KRATOS_ERROR << "BODY_FORCE not provided for property " << this->GetProperties().Id();

    //geometry: every segment must have non-zero length (curved 3-node elements are allowed)
    for (unsigned int k = 0; k < NumberOfSegments(); ++k)
    {
        unsigned int a, b;
        GetSegmentNodes(k, a, b);
        const array_1d<double, 3> d = GetGeometry()[b].GetInitialPosition().Coordinates()
                                    - GetGeometry()[a].GetInitialPosition().Coordinates();
        if (norm_2(d) == 0.0)
            KRATOS_ERROR << "Zero length segment found in element #" << Id()
                         << " (nodes " << GetGeometry()[a].Id() << ", " << GetGeometry()[b].Id() << ")";
    }

    return 0;

    KRATOS_CATCH("");
}

} // Namespace Kratos
