/* *********************************************************
 *
 *   Project Name:        KratosStructuralApplication
 *   Last Modified by:    $Author: vladislav, hbui $
 *   Date:                $Date: 2015-07-28 $
 *   Revision:            $Revision: 1.0 $
 *
 * ***********************************************************/

// System includes
#include <cmath>
#include <vector>

// External includes

// Project includes
#include "timoshenko_beam_element.h"
#include "structural_application_variables.h"

namespace Kratos
{

namespace
{
    // Gauss-Legendre points and weights on [-1, 1] (Newton iteration on the Legendre polynomial).
    // Used for the body load, which on a curved element involves the non-polynomial |dX/dxi|.
    void GaussLegendreRule(const unsigned int n, std::vector<double>& rPoints, std::vector<double>& rWeights)
    {
        rPoints.resize(n);
        rWeights.resize(n);
        const double pi = std::acos(-1.0);
        for (unsigned int i = 0; i < n; ++i)
        {
            double x = std::cos(pi * (i + 0.75) / (n + 0.5));
            double dp = 0.0;
            for (unsigned int it = 0; it < 100; ++it)
            {
                double p0 = 1.0, p1 = x;
                for (unsigned int k = 2; k <= n; ++k)
                {
                    const double p2 = ((2.0*k - 1.0)*x*p1 - (k - 1.0)*p0) / k;
                    p0 = p1;
                    p1 = p2;
                }
                dp = n * (x*p1 - p0) / (x*x - 1.0);
                const double dx = p1 / dp;
                x -= dx;
                if (std::abs(dx) < 1.0e-15)
                    break;
            }
            rPoints[i]  = x;
            rWeights[i] = 2.0 / ((1.0 - x*x) * dp * dp);
        }
    }

    // number of points of the body-load rule: exact for straight elements, accurate to
    // round-off for curved 3-node elements
    const unsigned int BODY_LOAD_INTEGRATION_POINTS = 10;
}

    //*****************************************************************************
    //*****************************************************************************

    // Constructors
    TimoshenkoBeamElement::TimoshenkoBeamElement( IndexType NewId, GeometryType::Pointer pGeometry )
    : Element( NewId, pGeometry )
    {
    }

    TimoshenkoBeamElement::TimoshenkoBeamElement( IndexType NewId, GeometryType::Pointer pGeometry,  PropertiesType::Pointer pProperties )
    : Element( NewId, pGeometry, pProperties )
    {
        KRATOS_TRY

        unsigned int dimension = GetGeometry().WorkingSpaceDimension();  // checks dimension of problem

        if (dimension != 3)
            KRATOS_ERROR << "This element only works in 3D space";

        KRATOS_CATCH("")
    }

    Element::Pointer TimoshenkoBeamElement::Create( IndexType NewId, GeometryType::Pointer pGeom, PropertiesType::Pointer pProperties ) const
    {
        return Element::Pointer( new TimoshenkoBeamElement( NewId, pGeom, pProperties ) );
    }

    Element::Pointer TimoshenkoBeamElement::Create(IndexType NewId, NodesArrayType const& ThisNodes,
            PropertiesType::Pointer pProperties) const
    {
        return Element::Pointer( new TimoshenkoBeamElement( NewId, GetGeometry().Create(ThisNodes), pProperties ) );
    }

    // Destructor
    TimoshenkoBeamElement::~TimoshenkoBeamElement()
    {
    }

    //************************************************************************************
    //THIS IS THE INITIALIZATION OF THE ELEMENT (CALLED AT THE BEGIN OF EACH CALCULATION)
    //************************************************************************************

    void TimoshenkoBeamElement::Initialize(const ProcessInfo& rCurrentProcessInfo)
    {
        KRATOS_TRY

        CalculateSectionProperties();

        unsigned int number_of_nodes = GetGeometry().size();

        // the integration rules (reduced for the stiffness, full for the output) are
        // derived from the number of nodes, see GetStiffnessIntegrationMethod / GetIntegrationMethod
        if (number_of_nodes != 2 && number_of_nodes != 3)
        {
            KRATOS_ERROR << "TimoshenkoBeamElement #" << Id() << " supports only 2 or 3 nodes, got " << number_of_nodes;
        }

        if (rCurrentProcessInfo[RESET_CONFIGURATION] == 0)
        {
            mInitialDisp.resize(number_of_nodes, 3, false);
            noalias(mInitialDisp) = ZeroMatrix(number_of_nodes, 3);
            mInitialRot.resize(number_of_nodes, 3, false);
            noalias(mInitialRot) = ZeroMatrix(number_of_nodes, 3);

            mPreForces.resize(6*number_of_nodes, false);
            noalias(mPreForces) = ZeroVector(6*number_of_nodes);

            mCurrentForces.resize(6*number_of_nodes, false);
            noalias(mCurrentForces) = ZeroVector(6*number_of_nodes);
        }
        else if (rCurrentProcessInfo[RESET_CONFIGURATION] == 1) // stress-free reactivation in the current configuration
        {
            if (mInitialDisp.size1() != number_of_nodes || mInitialDisp.size2() != 3)
                mInitialDisp.resize( number_of_nodes, 3, false );

            if (mInitialRot.size1() != number_of_nodes || mInitialRot.size2() != 3)
                mInitialRot.resize( number_of_nodes, 3, false );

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

    //************************************************************************************
    //************************************************************************************

    void TimoshenkoBeamElement::ResetConstitutiveLaw()
    {
        KRATOS_TRY

        noalias(mCurrentForces) = mPreForces;

        KRATOS_CATCH( "" )
    }

    //************************************************************************************
    //************************************************************************************

    TimoshenkoBeamElement::IntegrationMethod TimoshenkoBeamElement::GetIntegrationMethod() const
    {
        return (GetGeometry().size() == 3) ? IntegrationMethod::GI_GAUSS_3 : IntegrationMethod::GI_GAUSS_2;
    }

    //************************************************************************************
    //************************************************************************************

    void TimoshenkoBeamElement::InitializeSolutionStep(const ProcessInfo& CurrentProcessInfo)
    {
    }

    //************************************************************************************
    //************************************************************************************

    void TimoshenkoBeamElement::FinalizeSolutionStep(const ProcessInfo& CurrentProcessInfo)
    {
    }

    //*************************************************************************************
    //*************************************************************************************

    void TimoshenkoBeamElement::CalculateSectionProperties()
    {
        KRATOS_TRY

        //**********************************************************************************
        // Initializing area
        //**********************************************************************************
        mArea = GetProperties()[AREA];
        //**********************************************************************************
        // Initializing effective shear area for rectangular cross section
        //**********************************************************************************
        mArea_y = GetProperties()[AREA_Y];
        mArea_z = GetProperties()[AREA_Z];
        //**********************************************************************************
        // Calculating moments of inertia
        //**********************************************************************************
        mInertia_x = GetProperties()[INERTIA_X];
        mInertia_y = GetProperties()[INERTIA_Y];
        mInertia_z = GetProperties()[INERTIA_Z];

        KRATOS_CATCH( "" )
    }

    //*************************************************************************************
    //*************************************************************************************

    void TimoshenkoBeamElement::GetDofList(DofsVectorType& ElementalDofList, const ProcessInfo&
            CurrentProcessInfo) const
    {
        unsigned int number_of_nodes = GetGeometry().size();
        ElementalDofList.resize(0);

        if (number_of_nodes == 2)
        {
            ElementalDofList.push_back(GetGeometry()[0].pGetDof(DISPLACEMENT_X));
            ElementalDofList.push_back(GetGeometry()[0].pGetDof(DISPLACEMENT_Y));
            ElementalDofList.push_back(GetGeometry()[0].pGetDof(DISPLACEMENT_Z));
            ElementalDofList.push_back(GetGeometry()[0].pGetDof(ROTATION_X));
            ElementalDofList.push_back(GetGeometry()[0].pGetDof(ROTATION_Y));
            ElementalDofList.push_back(GetGeometry()[0].pGetDof(ROTATION_Z));
            ElementalDofList.push_back(GetGeometry()[1].pGetDof(DISPLACEMENT_X));
            ElementalDofList.push_back(GetGeometry()[1].pGetDof(DISPLACEMENT_Y));
            ElementalDofList.push_back(GetGeometry()[1].pGetDof(DISPLACEMENT_Z));
            ElementalDofList.push_back(GetGeometry()[1].pGetDof(ROTATION_X));
            ElementalDofList.push_back(GetGeometry()[1].pGetDof(ROTATION_Y));
            ElementalDofList.push_back(GetGeometry()[1].pGetDof(ROTATION_Z));
        }
        else if (number_of_nodes == 3)
        {
            ElementalDofList.push_back(GetGeometry()[0].pGetDof(DISPLACEMENT_X));
            ElementalDofList.push_back(GetGeometry()[0].pGetDof(DISPLACEMENT_Y));
            ElementalDofList.push_back(GetGeometry()[0].pGetDof(DISPLACEMENT_Z));
            ElementalDofList.push_back(GetGeometry()[0].pGetDof(ROTATION_X));
            ElementalDofList.push_back(GetGeometry()[0].pGetDof(ROTATION_Y));
            ElementalDofList.push_back(GetGeometry()[0].pGetDof(ROTATION_Z));
            ElementalDofList.push_back(GetGeometry()[1].pGetDof(DISPLACEMENT_X));
            ElementalDofList.push_back(GetGeometry()[1].pGetDof(DISPLACEMENT_Y));
            ElementalDofList.push_back(GetGeometry()[1].pGetDof(DISPLACEMENT_Z));
            ElementalDofList.push_back(GetGeometry()[1].pGetDof(ROTATION_X));
            ElementalDofList.push_back(GetGeometry()[1].pGetDof(ROTATION_Y));
            ElementalDofList.push_back(GetGeometry()[1].pGetDof(ROTATION_Z));
            ElementalDofList.push_back(GetGeometry()[2].pGetDof(DISPLACEMENT_X));
            ElementalDofList.push_back(GetGeometry()[2].pGetDof(DISPLACEMENT_Y));
            ElementalDofList.push_back(GetGeometry()[2].pGetDof(DISPLACEMENT_Z));
            ElementalDofList.push_back(GetGeometry()[2].pGetDof(ROTATION_X));
            ElementalDofList.push_back(GetGeometry()[2].pGetDof(ROTATION_Y));
            ElementalDofList.push_back(GetGeometry()[2].pGetDof(ROTATION_Z));
        }
    }

    //************************************************************************************
    //************************************************************************************

    void TimoshenkoBeamElement::EquationIdVector(EquationIdVectorType& rResult,
            const ProcessInfo& CurrentProcessInfo) const
    {
        unsigned int number_of_nodes = GetGeometry().size();
        if (number_of_nodes == 2)
        {
            if(rResult.size() != 12)
                rResult.resize(12, false);

            rResult[0]    = GetGeometry()[0].GetDof(DISPLACEMENT_X).EquationId();
            rResult[1]    = GetGeometry()[0].GetDof(DISPLACEMENT_Y).EquationId();
            rResult[2]    = GetGeometry()[0].GetDof(DISPLACEMENT_Z).EquationId();
            rResult[3]    = GetGeometry()[0].GetDof(ROTATION_X).EquationId();
            rResult[4]    = GetGeometry()[0].GetDof(ROTATION_Y).EquationId();
            rResult[5]    = GetGeometry()[0].GetDof(ROTATION_Z).EquationId();
            rResult[6]    = GetGeometry()[1].GetDof(DISPLACEMENT_X).EquationId();
            rResult[7]    = GetGeometry()[1].GetDof(DISPLACEMENT_Y).EquationId();
            rResult[8]    = GetGeometry()[1].GetDof(DISPLACEMENT_Z).EquationId();
            rResult[9]    = GetGeometry()[1].GetDof(ROTATION_X).EquationId();
            rResult[10]   = GetGeometry()[1].GetDof(ROTATION_Y).EquationId();
            rResult[11]   = GetGeometry()[1].GetDof(ROTATION_Z).EquationId();
        }
        else if (number_of_nodes == 3)
        {
            if(rResult.size() != 18)
                rResult.resize(18, false);

            rResult[0]    = GetGeometry()[0].GetDof(DISPLACEMENT_X).EquationId();
            rResult[1]    = GetGeometry()[0].GetDof(DISPLACEMENT_Y).EquationId();
            rResult[2]    = GetGeometry()[0].GetDof(DISPLACEMENT_Z).EquationId();
            rResult[3]    = GetGeometry()[0].GetDof(ROTATION_X).EquationId();
            rResult[4]    = GetGeometry()[0].GetDof(ROTATION_Y).EquationId();
            rResult[5]    = GetGeometry()[0].GetDof(ROTATION_Z).EquationId();
            rResult[6]    = GetGeometry()[1].GetDof(DISPLACEMENT_X).EquationId();
            rResult[7]    = GetGeometry()[1].GetDof(DISPLACEMENT_Y).EquationId();
            rResult[8]    = GetGeometry()[1].GetDof(DISPLACEMENT_Z).EquationId();
            rResult[9]    = GetGeometry()[1].GetDof(ROTATION_X).EquationId();
            rResult[10]   = GetGeometry()[1].GetDof(ROTATION_Y).EquationId();
            rResult[11]   = GetGeometry()[1].GetDof(ROTATION_Z).EquationId();
            rResult[12]   = GetGeometry()[2].GetDof(DISPLACEMENT_X).EquationId();
            rResult[13]   = GetGeometry()[2].GetDof(DISPLACEMENT_Y).EquationId();
            rResult[14]   = GetGeometry()[2].GetDof(DISPLACEMENT_Z).EquationId();
            rResult[15]   = GetGeometry()[2].GetDof(ROTATION_X).EquationId();
            rResult[16]   = GetGeometry()[2].GetDof(ROTATION_Y).EquationId();
            rResult[17]   = GetGeometry()[2].GetDof(ROTATION_Z).EquationId();
        }
    }

    //************************************************************************************
    //************************************************************************************

    /**
     * This function provides the place to perform checks on the completeness of the input.
     * It is designed to be called only once (or anyway, not often) typically at the beginning
     * of the calculations, so to verify that nothing is missing from the input
     * or that no common error is found.
     * @param rCurrentProcessInfo
     */
    int TimoshenkoBeamElement::Check(const ProcessInfo& rCurrentProcessInfo) const
    {
        KRATOS_TRY

        // verify that the area is given by properties
        if (this->GetProperties().Has(AREA) == false)
        {
            KRATOS_ERROR << "AREA not provided for this element " << this->Id();
        }

        if (this->GetProperties().Has(AREA_Y) == false)
        {
            KRATOS_ERROR << "AREA_Y not provided for this element " << this->Id();
        }

        if (this->GetProperties().Has(AREA_Z) == false)
        {
            KRATOS_ERROR << "AREA_Z not provided for this element " << this->Id();
        }

        if (this->GetProperties().Has(YOUNG_MODULUS) == false)
        {
            KRATOS_ERROR << "YOUNG_MODULUS not provided for this element " << this->Id();
        }

        if (this->GetProperties().Has(POISSON_RATIO) == false)
        {
            KRATOS_ERROR << "POISSON_RATIO not provided for this element " << this->Id();
        }

        const unsigned int number_of_nodes = GetGeometry().size();
        if (number_of_nodes != 2 && number_of_nodes != 3)
        {
            KRATOS_ERROR << "TimoshenkoBeamElement #" << this->Id() << " supports only 2 or 3 nodes";
        }

        if (GetGeometry().Length() <= 0.0)
        {
            KRATOS_ERROR << "Element " << this->Id() << " has zero length";
        }

        for (unsigned int i = 0; i < number_of_nodes; ++i)
        {
            const auto& r_node = GetGeometry()[i];
            if (!r_node.HasDofFor(DISPLACEMENT_X) || !r_node.HasDofFor(DISPLACEMENT_Y) || !r_node.HasDofFor(DISPLACEMENT_Z)
             || !r_node.HasDofFor(ROTATION_X) || !r_node.HasDofFor(ROTATION_Y) || !r_node.HasDofFor(ROTATION_Z))
            {
                KRATOS_ERROR << "Missing DISPLACEMENT/ROTATION dofs on node " << r_node.Id() << " of element " << this->Id();
            }
        }

        // verify that the inertia is given by properties
        if (this->GetProperties().Has(INERTIA_X) == false)
        {
            KRATOS_ERROR << "INERTIA_X not provided for this element " << this->Id();
        }

        if (this->GetProperties().Has(INERTIA_Y) == false)
        {
            KRATOS_ERROR << "INERTIA_Y not provided for this element " << this->Id();
        }
        if (this->GetProperties().Has(INERTIA_Z) == false)
        {
            KRATOS_ERROR << "INERTIA_Z not provided for this element " << this->Id();
        }

        // body load: A * (DENSITY * GRAVITY + BODY_FORCE), both parts optional
        if (this->GetProperties().Has(GRAVITY) && norm_2(this->GetProperties()[GRAVITY]) > 0.0
            && this->GetProperties().Has(DENSITY) == false)
        {
            KRATOS_ERROR << "GRAVITY is given but DENSITY is not provided for this element " << this->Id();
        }

        return 0;

        KRATOS_CATCH("");
    }

    //************************************************************************************
    //************************************************************************************

    void TimoshenkoBeamElement::EvaluateShapeFunctions(const double Xi, Vector& rN, Vector& rDN_De) const
    {
        // Line3D2: nodes 0, 1 at xi = -1, 1;  Line3D3: nodes 0, 1 at xi = -1, 1, node 2 (middle) at xi = 0
        const unsigned int number_of_nodes = GetGeometry().size();

        if (rN.size() != number_of_nodes)
            rN.resize(number_of_nodes, false);
        if (rDN_De.size() != number_of_nodes)
            rDN_De.resize(number_of_nodes, false);

        if (number_of_nodes == 2)
        {
            rN[0] = 0.5*(1.0 - Xi);       rN[1] = 0.5*(1.0 + Xi);
            rDN_De[0] = -0.5;             rDN_De[1] = 0.5;
        }
        else
        {
            rN[0] = 0.5*Xi*(Xi - 1.0);    rN[1] = 0.5*Xi*(Xi + 1.0);    rN[2] = 1.0 - Xi*Xi;
            rDN_De[0] = Xi - 0.5;         rDN_De[1] = Xi + 0.5;         rDN_De[2] = -2.0*Xi;
        }
    }

    //************************************************************************************
    //************************************************************************************

    void TimoshenkoBeamElement::CalculateDistributedLoad(array_1d<double, 3>& rGlobalLoad) const
    {
        // load per unit length in global axes: A * (DENSITY * GRAVITY + BODY_FORCE)
        noalias(rGlobalLoad) = ZeroVector(3);

        if (GetProperties().Has(GRAVITY) && GetProperties().Has(DENSITY))
            noalias(rGlobalLoad) += GetProperties()[DENSITY] * GetProperties()[GRAVITY];
        if (GetProperties().Has(BODY_FORCE))
            noalias(rGlobalLoad) += GetProperties()[BODY_FORCE];

        rGlobalLoad *= mArea;
    }

    //************************************************************************************
    //************************************************************************************

    void TimoshenkoBeamElement::CalculateBodyForceVector(Vector& rGlobalBody) const
    {
        KRATOS_TRY

        //************************************************************************************
        // Consistent nodal loads of the distributed body load q (per unit length, global axes):
        //   f_i = int N_i q ds = int_{-1}^{1} N_i(xi) q |dX0/dxi| dxi
        // Only the translational dofs are loaded: in the Timoshenko element the rotations are
        // interpolated independently, so a distributed force produces no nodal moments.
        //************************************************************************************

        const unsigned int number_of_nodes = GetGeometry().size();
        const unsigned int mat_size = 6*number_of_nodes;

        if (rGlobalBody.size() != mat_size)
            rGlobalBody.resize(mat_size, false);
        noalias(rGlobalBody) = ZeroVector(mat_size);

        array_1d<double, 3> q;
        CalculateDistributedLoad(q);

        if (norm_2(q) == 0.0)
            return;

        std::vector<double> points, weights;
        GaussLegendreRule(BODY_LOAD_INTEGRATION_POINTS, points, weights);

        Vector N, DN_De;
        array_1d<double, 3> tangent;

        for (unsigned int g = 0; g < points.size(); ++g)
        {
            EvaluateShapeFunctions(points[g], N, DN_De);

            noalias(tangent) = ZeroVector(3);
            for (unsigned int i = 0; i < number_of_nodes; ++i)
                noalias(tangent) += DN_De[i] * GetGeometry()[i].GetInitialPosition().Coordinates();
            const double ds = norm_2(tangent) * weights[g];

            for (unsigned int i = 0; i < number_of_nodes; ++i)
                for (unsigned int j = 0; j < 3; ++j)
                    rGlobalBody[6*i + j] += N[i] * q[j] * ds;
        }

        KRATOS_CATCH("")
    }

    //************************************************************************************
    //************************************************************************************

    void TimoshenkoBeamElement::CalculateLoadResultant(const double XiEnd, const array_1d<double, 3>& rPoint,
            const array_1d<double, 3>& rLoad, array_1d<double, 3>& rForce, array_1d<double, 3>& rMoment) const
    {
        KRATOS_TRY

        // resultant force and moment about rPoint of the distributed load rLoad (per unit length)
        // acting on the part of the element between xi = -1 and xi = XiEnd
        noalias(rForce)  = ZeroVector(3);
        noalias(rMoment) = ZeroVector(3);

        if (norm_2(rLoad) == 0.0 || XiEnd <= -1.0)
            return;

        const unsigned int number_of_nodes = GetGeometry().size();

        std::vector<double> points, weights;
        GaussLegendreRule(BODY_LOAD_INTEGRATION_POINTS, points, weights);

        const double scale = 0.5*(XiEnd + 1.0);   // map [-1, 1] -> [-1, XiEnd]

        Vector N, DN_De;
        array_1d<double, 3> tangent, X, arm, load;

        for (unsigned int g = 0; g < points.size(); ++g)
        {
            const double xi = -1.0 + scale*(points[g] + 1.0);
            EvaluateShapeFunctions(xi, N, DN_De);

            noalias(tangent) = ZeroVector(3);
            noalias(X) = ZeroVector(3);
            for (unsigned int i = 0; i < number_of_nodes; ++i)
            {
                const array_1d<double, 3>& X0 = GetGeometry()[i].GetInitialPosition().Coordinates();
                noalias(tangent) += DN_De[i] * X0;
                noalias(X)       += N[i] * X0;
            }
            const double ds = norm_2(tangent) * weights[g] * scale;

            noalias(load) = ds * rLoad;
            noalias(arm) = X - rPoint;
            noalias(rForce) += load;
            rMoment[0] += arm[1]*load[2] - arm[2]*load[1];
            rMoment[1] += arm[2]*load[0] - arm[0]*load[2];
            rMoment[2] += arm[0]*load[1] - arm[1]*load[0];
        }

        KRATOS_CATCH("")
    }

    //*****************************************************************************
    //*****************************************************************************

    void TimoshenkoBeamElement::CalculateTransformationMatrix(Matrix& Rotation, const Vector& TangentialVector) const
    {
        KRATOS_TRY

        unsigned int number_of_nodes = GetGeometry().size();
        Vector Normal_zero(9); // vector containing directional cosines

        noalias(Normal_zero) =    zero_vector<double>(9);
        noalias(Rotation)    =    zero_matrix<double>(6*number_of_nodes, 6*number_of_nodes);

        double nx, ny, nz, theta;

        for ( unsigned int i = 0; i < 3; ++i )
        {
            Normal_zero[i] = TangentialVector[i];
        }

        nx = Normal_zero[0];
        ny = Normal_zero[1];
        nz = Normal_zero[2];

        // Exact comparisons with 0.0 made the local axes of (nearly) vertical members depend on
        // round-off noise in the coordinates (e.g. nx = ny = 1e-17 gave theta = 45 deg), which
        // changes the stiffness whenever INERTIA_Y != INERTIA_Z. Use a tolerance and atan2.
        if (std::sqrt(nx*nx + ny*ny) < 1.0e-10)
        {
            theta = 0.0; // vertical member: local y-axis = global Y
        }
        else
        {
            theta = std::atan2(ny, nx);
        }

        Normal_zero[3] = -sin(theta);
        Normal_zero[4] =  cos(theta);
        Normal_zero[5] =  0.0;
        Normal_zero[6] = -nz*cos(theta);
        Normal_zero[7] = -nz*sin(theta);
        Normal_zero[8] =  nx*cos(theta) + ny*sin(theta);

        // Generation of transformation matrix
        for (unsigned int kk=0; kk < 6*number_of_nodes; kk += 3)
        {
            for (unsigned int i=0; i<3; i++)
            {
                for(unsigned int j=0; j<3; j++)
                {
                    Rotation(i+kk,j+kk) = Normal_zero(3*j+i);
                }
            }
        }

        KRATOS_CATCH("")
    }

    //************************************************************************************
    //************************************************************************************

    void TimoshenkoBeamElement::CalculateConstitutiveMatrix(Matrix& C) const
    {
        const double Poisson = GetProperties()[POISSON_RATIO];
        const double Youngs  = GetProperties()[YOUNG_MODULUS];
        const double ShearModulus = Youngs / (2.0*(1.0 + Poisson));

        if (C.size1() != 6 || C.size2() != 6)
            C.resize(6, 6, false);
        noalias(C) = ZeroMatrix(6, 6);

        C(0, 0) = mArea * Youngs;           // EA
        C(1, 1) = mArea_y * ShearModulus;   // GAy
        C(2, 2) = mArea_z * ShearModulus;   // GAz
        C(3, 3) = mInertia_x * ShearModulus;// GJ
        C(4, 4) = mInertia_y * Youngs;      // EIy
        C(5, 5) = mInertia_z * Youngs;      // EIz
    }

    //************************************************************************************
    //************************************************************************************

    void TimoshenkoBeamElement::CalculateTangentialVector(Vector& TangentialVector, const Matrix& DN_De) const
    {
        const unsigned int number_of_nodes = GetGeometry().size();

        if (TangentialVector.size() != 3)
            TangentialVector.resize(3, false);
        noalias(TangentialVector) = ZeroVector(3);

        // tangent in the reference (initial) configuration
        for ( unsigned int n = 0; n < number_of_nodes; ++n )
        {
            TangentialVector[0] += GetGeometry()[n].X0() * DN_De( n, 0 );
            TangentialVector[1] += GetGeometry()[n].Y0() * DN_De( n, 0 );
            TangentialVector[2] += GetGeometry()[n].Z0() * DN_De( n, 0 );
        }
        TangentialVector *= (1.0 / norm_2(TangentialVector));
    }

    //************************************************************************************
    //************************************************************************************

    void TimoshenkoBeamElement::GetCurrentDisplacementVector(Vector& rDisplacement) const
    {
        const unsigned int number_of_nodes = GetGeometry().size();

        if (rDisplacement.size() != 6*number_of_nodes)
            rDisplacement.resize(6*number_of_nodes, false);

        // generalized displacements relative to the stress-free state (see Initialize)
        for (unsigned int i = 0; i < number_of_nodes; ++i)
        {
            const array_1d<double, 3>& disp = GetGeometry()[i].FastGetSolutionStepValue(DISPLACEMENT);
            const array_1d<double, 3>& rot  = GetGeometry()[i].FastGetSolutionStepValue(ROTATION);
            for (unsigned int j = 0; j < 3; ++j)
            {
                rDisplacement(6*i + j    ) = disp[j] - mInitialDisp(i, j);
                rDisplacement(6*i + j + 3) = rot[j]  - mInitialRot(i, j);
            }
        }
    }

    //************************************************************************************
    //************************************************************************************

    void TimoshenkoBeamElement::CalculateLocalMatrix(Matrix& LocalMatrix) const
    {
        KRATOS_TRY

        unsigned int number_of_nodes = GetGeometry().size();

        //this is the size of the elements stiffness matrix/force vector
        unsigned int mat_size = number_of_nodes * 6;

        if(LocalMatrix.size1() != mat_size || LocalMatrix.size2() != mat_size)
        {
            LocalMatrix.resize(mat_size, mat_size, false);
        }
        noalias(LocalMatrix) = ZeroMatrix(mat_size, mat_size);

        //Initialize local variables
        Matrix B( 6, mat_size );
        Matrix C( 6, 6 );
        CalculateConstitutiveMatrix(C);

        Matrix DN_DX( number_of_nodes, 1 );
        Vector N( number_of_nodes );

        //reading integration points, shape function values and local gradients
        const GeometryType::IntegrationPointsArrayType& integration_points = GetGeometry().IntegrationPoints( GetStiffnessIntegrationMethod() );

        const GeometryType::ShapeFunctionsGradientsType& DN_De = GetGeometry().ShapeFunctionsLocalGradients( GetStiffnessIntegrationMethod() );

        const Matrix& Ncontainer = GetGeometry().ShapeFunctionsValues( GetStiffnessIntegrationMethod() );

        GeometryType::JacobiansType J0;
        this->GetGeometry().Jacobian0( J0, GetStiffnessIntegrationMethod() );

        /////////////////////////////////////////////////////////////////////////
        //// Integration in space over quadrature points
        /////////////////////////////////////////////////////////////////////////
        for ( unsigned int PointNumber = 0; PointNumber < integration_points.size(); ++PointNumber )
        {
            double DetJ0 = std::sqrt(MathUtils<double>::Det(Matrix(prod(trans(J0[PointNumber]), J0[PointNumber]))));

            noalias( DN_DX ) = DN_De[PointNumber] / DetJ0;

            //Initializing B_Operator at the current integration point
            noalias( N ) = row( Ncontainer, PointNumber );
            CalculateBoperator( B, DN_DX, N );

            //calculating weights for integration on the reference configuration
            double IntToReferenceWeight = integration_points[PointNumber].Weight();

            //calculate stiffness matrix
            noalias( LocalMatrix ) +=
                prod( trans(B), (IntToReferenceWeight * DetJ0) * Matrix(prod(C, B)));
        }

        KRATOS_CATCH("")
    }

    //************************************************************************************
    //************************************************************************************

    void TimoshenkoBeamElement::CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix,
            const ProcessInfo& rCurrentProcessInfo)
    {
        KRATOS_TRY

        CalculateGlobalStiffnessMatrix(rLeftHandSideMatrix);

        KRATOS_CATCH("")
    }

    //************************************************************************************
    //************************************************************************************

    void TimoshenkoBeamElement::CalculateGlobalStiffnessMatrix(Matrix& rLeftHandSideMatrix) const
    {
        KRATOS_TRY

        // Uniformly reduced integration (n-1 points for n nodes) to avoid shear locking

        unsigned int number_of_nodes = GetGeometry().size();
        unsigned int mat_size = number_of_nodes * 6;

        if (rLeftHandSideMatrix.size1() != mat_size
            || rLeftHandSideMatrix.size2() != mat_size)
        {
            rLeftHandSideMatrix.resize(mat_size, mat_size, false);
        }
        noalias(rLeftHandSideMatrix) = ZeroMatrix(mat_size, mat_size);

        //Initialize local variables
        Matrix B( 6, mat_size );
        Matrix C( 6, 6 );
        CalculateConstitutiveMatrix(C);

        Matrix DN_DX( number_of_nodes, 1 );
        Vector N( number_of_nodes );
        Matrix LocalMatrix(mat_size, mat_size);
        Matrix Rotation(mat_size, mat_size);
        Matrix AuxMatrix(mat_size, mat_size);
        Vector TangentialVector(3);

        //reading integration points, shape function values and local gradients
        const GeometryType::IntegrationPointsArrayType& integration_points = GetGeometry().IntegrationPoints( GetStiffnessIntegrationMethod() );

        const GeometryType::ShapeFunctionsGradientsType& DN_De = GetGeometry().ShapeFunctionsLocalGradients( GetStiffnessIntegrationMethod() );

        const Matrix& Ncontainer = GetGeometry().ShapeFunctionsValues( GetStiffnessIntegrationMethod() );

        GeometryType::JacobiansType J0;
        this->GetGeometry().Jacobian0( J0, GetStiffnessIntegrationMethod() );

        /////////////////////////////////////////////////////////////////////////
        //// Integration in space over quadrature points
        /////////////////////////////////////////////////////////////////////////
        for ( unsigned int PointNumber = 0; PointNumber < integration_points.size(); ++PointNumber )
        {
            double DetJ0 = std::sqrt(MathUtils<double>::Det(Matrix(prod(trans(J0[PointNumber]), J0[PointNumber]))));

            noalias( DN_DX ) = DN_De[PointNumber] / DetJ0;

            // Initializing B_Operator at the current integration point
            noalias( N ) = row( Ncontainer, PointNumber );
            CalculateBoperator( B, DN_DX, N );

            // calculating weights for integration on the reference configuration
            double IntToReferenceWeight = integration_points[PointNumber].Weight();

            // calculate local stiffness matrix
            noalias( LocalMatrix ) =
                prod( trans(B), (IntToReferenceWeight * DetJ0) * Matrix(prod(C, B)));

            // calculate tangential vector and the transformation matrix
            CalculateTangentialVector(TangentialVector, DN_De[PointNumber]);
            CalculateTransformationMatrix(Rotation, TangentialVector);

            // contribute to the elemental stiffness matrix: K = R * K_local * R^T
            noalias(AuxMatrix) = prod(Rotation, LocalMatrix);
            noalias(rLeftHandSideMatrix) += prod(AuxMatrix, Matrix(trans(Rotation)));
        }

        KRATOS_CATCH("")
    }

    //************************************************************************************
    //************************************************************************************

    void TimoshenkoBeamElement::CalculateLocalSystem(MatrixType& rLeftHandSideMatrix,
            VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo)
    {
        KRATOS_TRY

        CalculateGlobalStiffnessMatrix(rLeftHandSideMatrix);
        CalculateResidual(rLeftHandSideMatrix, rRightHandSideVector);

        KRATOS_CATCH("")
    }

    //************************************************************************************
    //************************************************************************************

    void TimoshenkoBeamElement::CalculateRightHandSide(VectorType& rRightHandSideVector,
            const ProcessInfo& rCurrentProcessInfo)
    {
        KRATOS_TRY

        Matrix K;
        CalculateGlobalStiffnessMatrix(K);
        CalculateResidual(K, rRightHandSideVector);

        KRATOS_CATCH("")
    }

    //************************************************************************************
    //************************************************************************************

    void TimoshenkoBeamElement::CalculateResidual(const Matrix& rStiffness, Vector& rRightHandSideVector)
    {
        KRATOS_TRY

        // residual = f_body - K u + f_pre  (linear elastic), same as the Bernoulli BeamElement
        const unsigned int mat_size = 6*GetGeometry().size();

        if (rRightHandSideVector.size() != mat_size)
            rRightHandSideVector.resize(mat_size, false);

        // external (body) forces
        CalculateBodyForceVector(rRightHandSideVector);

        // internal forces
        Vector CurrentDisplacement;
        GetCurrentDisplacementVector(CurrentDisplacement);

        if (mCurrentForces.size() != mat_size)
            mCurrentForces.resize(mat_size, false);
        noalias(mCurrentForces) = prod(rStiffness, CurrentDisplacement);

        noalias(rRightHandSideVector) -= mCurrentForces;

        if (mPreForces.size() == mat_size)
            noalias(rRightHandSideVector) += mPreForces;

        KRATOS_CATCH("")
    }

    //************************************************************************************
    //************************************************************************************

    void TimoshenkoBeamElement::CalculateBoperator( Matrix& B_Operator, const Matrix& DN_DX, const Vector& N ) const
    {
        KRATOS_TRY

        const unsigned int number_of_nodes = GetGeometry().PointsNumber();

        noalias( B_Operator ) = ZeroMatrix( 6, 6*number_of_nodes );

        // generalized strains in local axes (x along the beam):
        //   [ eps_x, gamma_xy, gamma_xz, kappa_x (twist), kappa_y, kappa_z ]
        //   gamma_xy = dv/dx - theta_z,  gamma_xz = dw/dx + theta_y
        // N   : shape function values at the current integration point
        // DN_DX: shape function derivatives w.r.t. the arc length at that point
        for ( unsigned int i = 0; i < number_of_nodes; ++i )
        {
            B_Operator( 0, i*6 ) = DN_DX( i, 0 );

            B_Operator( 1, i*6 + 1 ) = DN_DX( i, 0 );
            B_Operator( 1, i*6 + 5 ) = -N( i );

            B_Operator( 2, i*6 + 2 ) = DN_DX( i, 0 );
            B_Operator( 2, i*6 + 4 ) = N( i );

            B_Operator( 3, i*6 + 3 ) = DN_DX( i, 0 );

            B_Operator( 4, i*6 + 4 ) = DN_DX( i, 0 );

            B_Operator( 5, i*6 + 5 ) = DN_DX( i, 0 );
        }

        KRATOS_CATCH( "" )
    }

    //************************************************************************************
    //************************************************************************************

    void TimoshenkoBeamElement::CalculateSectionForces( std::vector<Vector>& rSectionForces, std::vector<Matrix>& rLocalAxes ) const
    {
        KRATOS_TRY

        //************************************************************************************
        // Section forces by equilibrium, at the points of GetIntegrationMethod() (full rule):
        //   P = K u - f_body - f_pre     global forces exerted by the nodes on the element
        //   F(X) = -( sum_{xi_i < xi} P_i^F + int_{-1}^{xi} q ds )
        //   M(X) = -( sum_{xi_i < xi} [ P_i^M + (X_i - X) x P_i^F ] + int_{-1}^{xi} (x - X) x q ds )
        // i.e. the resultants on the section face whose outward normal is the local +x axis
        // (pointing from node 0 towards node 1); N > 0 means tension. This is exact for
        // statics, also for a curved 3-node element, and independent of the shear strain field,
        // which in the reduced-integration element is only meaningful at the reduced points.
        // Output in local axes [N, Vy, Vz, T, My, Mz].
        //************************************************************************************

        const unsigned int number_of_nodes = GetGeometry().size();
        const unsigned int mat_size = 6 * number_of_nodes;

        const IntegrationMethod output_method = GetIntegrationMethod();
        const GeometryType::IntegrationPointsArrayType& integration_points = GetGeometry().IntegrationPoints( output_method );
        const GeometryType::ShapeFunctionsGradientsType& DN_De = GetGeometry().ShapeFunctionsLocalGradients( output_method );
        const Matrix& Ncontainer = GetGeometry().ShapeFunctionsValues( output_method );

        // nodal forces on the element
        Matrix K;
        Vector GlobalDisplacement, BodyForces;
        CalculateGlobalStiffnessMatrix(K);
        GetCurrentDisplacementVector(GlobalDisplacement);
        CalculateBodyForceVector(BodyForces);

        Vector P = prod(K, GlobalDisplacement);
        noalias(P) -= BodyForces;
        if (mPreForces.size() == mat_size)
            noalias(P) -= mPreForces;

        // distributed load per unit length
        array_1d<double, 3> q;
        CalculateDistributedLoad(q);
        array_1d<double, 3> F_load, M_load;

        // natural coordinates of the nodes (Line3D2: -1, 1;  Line3D3: -1, 1, 0)
        const double node_xi[3] = { -1.0, 1.0, 0.0 };

        Matrix Rotation( mat_size, mat_size );
        Vector TangentialVector( 3 );
        array_1d<double, 3> X, arm, F, M, Fi;

        if (rSectionForces.size() != integration_points.size())
            rSectionForces.resize(integration_points.size());
        if (rLocalAxes.size() != integration_points.size())
            rLocalAxes.resize(integration_points.size());

        for ( unsigned int PointNumber = 0; PointNumber < integration_points.size(); ++PointNumber )
        {
            const double xi = integration_points[PointNumber].X();

            // position of the section (reference configuration, as used for the stiffness)
            noalias(X) = ZeroVector(3);
            for (unsigned int i = 0; i < number_of_nodes; ++i)
                noalias(X) += Ncontainer(PointNumber, i) * GetGeometry()[i].GetInitialPosition().Coordinates();

            // resultant of the nodal forces acting on the part [node 0, section]
            noalias(F) = ZeroVector(3);
            noalias(M) = ZeroVector(3);
            for (unsigned int i = 0; i < number_of_nodes; ++i)
            {
                if (node_xi[i] < xi)
                {
                    noalias(arm) = GetGeometry()[i].GetInitialPosition().Coordinates() - X;
                    for (unsigned int j = 0; j < 3; ++j)
                        Fi[j] = P[6*i + j];
                    noalias(F) += Fi;
                    M[0] += P[6*i + 3] + arm[1]*Fi[2] - arm[2]*Fi[1];
                    M[1] += P[6*i + 4] + arm[2]*Fi[0] - arm[0]*Fi[2];
                    M[2] += P[6*i + 5] + arm[0]*Fi[1] - arm[1]*Fi[0];
                }
            }

            // distributed load on the part [node 0, section]
            CalculateLoadResultant(xi, X, q, F_load, M_load);
            noalias(F) += F_load;
            noalias(M) += M_load;

            // local axes at the section (same construction as for the stiffness)
            CalculateTangentialVector(TangentialVector, DN_De[PointNumber]);
            CalculateTransformationMatrix(Rotation, TangentialVector);
            rLocalAxes[PointNumber] = subrange(Rotation, 0, 3, 0, 3);

            // section resultants (face with outward normal +x), in local axes
            if (rSectionForces[PointNumber].size() != 6)
                rSectionForces[PointNumber].resize(6, false);
            const array_1d<double, 3> F_local = -prod(trans(rLocalAxes[PointNumber]), F);
            const array_1d<double, 3> M_local = -prod(trans(rLocalAxes[PointNumber]), M);
            for (unsigned int j = 0; j < 3; ++j)
            {
                rSectionForces[PointNumber][j]     = F_local[j];
                rSectionForces[PointNumber][j + 3] = M_local[j];
            }
        }

        KRATOS_CATCH( "" )
    }

    //************************************************************************************
    //************************************************************************************

    void TimoshenkoBeamElement::CalculateOnIntegrationPoints( const Variable<double>& rVariable, std::vector<double>& rValues, const ProcessInfo& rCurrentProcessInfo )
    {
        KRATOS_TRY

        const GeometryType::IntegrationPointsArrayType& integration_points = GetGeometry().IntegrationPoints( GetIntegrationMethod() );

        if (rValues.size() != integration_points.size())
            rValues.resize(integration_points.size());

        if (rVariable == NORMAL_FORCE || rVariable == AXIAL_FORCE || rVariable == BENDING_MOMENT)
        {
            std::vector<Vector> section_forces;
            std::vector<Matrix> local_axes;
            CalculateSectionForces(section_forces, local_axes);

            for (unsigned int i = 0; i < integration_points.size(); ++i)
            {
                if (rVariable == NORMAL_FORCE || rVariable == AXIAL_FORCE)
                {
                    // N (tension positive). In this geometrically linear element the force
                    // normal to the cross-section and the force along the beam axis coincide;
                    // they differ only by second-order terms (N * shear angle), which are
                    // neglected in small-displacement Timoshenko theory.
                    rValues[i] = section_forces[i][0];
                }
                else
                {
                    // resultant bending moment; the signed components My, Mz are
                    // available through MOMENT (array_1d overload)
                    const double My = section_forces[i][4];
                    const double Mz = section_forces[i][5];
                    rValues[i] = std::sqrt(My*My + Mz*Mz);
                }
            }
        }
        else if (rVariable == YOUNG_MODULUS)
        {
            for (unsigned int i = 0; i < integration_points.size(); ++i)
            {
                rValues[i] = GetProperties()[YOUNG_MODULUS];
            }
        }
        else
        {
            for (unsigned int i = 0; i < integration_points.size(); ++i)
                rValues[i] = 0.0;
        }

        KRATOS_CATCH( "" )
    }

    //************************************************************************************
    //************************************************************************************

    void TimoshenkoBeamElement::CalculateOnIntegrationPoints( const Variable<array_1d<double, 3> >& rVariable, std::vector<array_1d<double, 3> >& rValues, const ProcessInfo& rCurrentProcessInfo )
    {
        KRATOS_TRY

        const GeometryType::IntegrationPointsArrayType& integration_points = GetGeometry().IntegrationPoints( GetIntegrationMethod() );

        if (rValues.size() != integration_points.size())
            rValues.resize(integration_points.size());

        if (rVariable == FORCE || rVariable == MOMENT)
        {
            std::vector<Vector> section_forces;
            std::vector<Matrix> local_axes;
            CalculateSectionForces(section_forces, local_axes);

            // FORCE = (N, Vy, Vz), MOMENT = (T, My, Mz) in local axes, rotated to global axes:
            // v_global = R * v_local, R = [e1 e2 e3] of the integration point
            const unsigned int offset = (rVariable == FORCE) ? 0 : 3;
            array_1d<double, 3> local_value;
            for (unsigned int i = 0; i < integration_points.size(); ++i)
            {
                for (unsigned int j = 0; j < 3; ++j)
                    local_value[j] = section_forces[i][offset + j];
                noalias(rValues[i]) = prod(local_axes[i], local_value);
            }
        }
        else if(rVariable == INTEGRATION_POINT_GLOBAL_IN_REFERENCE_CONFIGURATION)
        {
            Vector N( this->GetGeometry().size() );

            for(std::size_t point = 0; point < integration_points.size(); ++point)
            {
                this->GetGeometry().ShapeFunctionsValues( N, integration_points[point] );

                noalias( rValues[point] ) = ZeroVector(3);
                for(std::size_t i = 0 ; i < this->GetGeometry().size() ; ++i)
                    noalias( rValues[point] ) += N[i] * this->GetGeometry()[i].GetInitialPosition();
            }
        }
        else
        {
            for (unsigned int i = 0; i < integration_points.size(); ++i)
                noalias(rValues[i]) = ZeroVector(3);
        }

        KRATOS_CATCH( "" )
    }

    //************************************************************************************
    //************************************************************************************

    void TimoshenkoBeamElement::SetValuesOnIntegrationPoints( const Variable<Vector>& rVariable,
            const std::vector<Vector>& rValues, const ProcessInfo& rCurrentProcessInfo )
    {
        if (rVariable == PRESTRESS || rVariable == INSITU_STRESS)
        {
            const unsigned int mat_size = 6*GetGeometry().size();

            if (rValues.size() == 0 || rValues[0].size() != mat_size)
                KRATOS_ERROR << "TimoshenkoBeamElement #" << Id() << ": " << rVariable.Name()
                             << " must be a vector of size " << mat_size << " (global nodal forces)";

            if (mPreForces.size() != mat_size)
                mPreForces.resize(mat_size, false);
            noalias(mPreForces) = rValues[0];
        }
    }

    //************************************************************************************
    //************************************************************************************

    void TimoshenkoBeamElement::CalculateOnIntegrationPoints( const Variable<Vector>& rVariable,
            std::vector<Vector>& rValues, const ProcessInfo& rCurrentProcessInfo )
    {
        const unsigned int mat_size = 6*GetGeometry().size();

        if (rVariable == STRESSES)
        {
            // global nodal forces K*u of the last residual evaluation
            if (rValues.size() != 1)
                rValues.resize(1);
            rValues[0].resize(mat_size, false);
            if (mCurrentForces.size() == mat_size)
                noalias(rValues[0]) = mCurrentForces;
            else
                noalias(rValues[0]) = ZeroVector(mat_size);
        }
        else if (rVariable == INSITU_STRESS || rVariable == PRESTRESS)
        {
            if (rValues.size() != 1)
                rValues.resize(1);
            rValues[0].resize(mat_size, false);
            if (mPreForces.size() == mat_size)
                noalias(rValues[0]) = mPreForces;
            else
                noalias(rValues[0]) = ZeroVector(mat_size);
        }
    }

} // Namespace Kratos
