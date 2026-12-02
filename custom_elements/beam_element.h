
//   Project Name:        Kratos
//   Last Modified by:    $Author: nelson, hbui $
//   Date:                $Date: 2008-12-10 11:10:16 $
//   Revision:            $Revision: 1.2 $
//
//   Euler-Bernoulli beam element for 2-node (Line3D2) and 3-node (Line3D3) geometries.
//
//   Local axes: x along the beam (node 0 -> node 1), y and z the section axes.
//   Local dofs per node: (u, v, w, theta_x, theta_y, theta_z), with
//       theta_z =  dv/dx,   theta_y = -dw/dx   (Bernoulli kinematics)
//   Interpolation:
//       axial u and twist theta_x : Lagrange, degree n-1   (n = number of nodes)
//       bending v and w           : Hermite,  degree 2n-1  (cubic for 2 nodes, quintic for 3 nodes)
//   The 3-node element must be straight; the middle node may be anywhere between the end nodes.
//
//   Section properties (properties), same as TimoshenkoBeamElement:
//       AREA       cross section area
//       INERTIA_X  torsional constant J
//       INERTIA_Y  moment of inertia about local y (bending in the local x-z plane)
//       INERTIA_Z  moment of inertia about local z (bending in the local x-y plane)
//   Legacy inputs, used only if the above are not given:
//       CROSS_AREA (properties) or AREA (element value)
//       LOCAL_INERTIA / INERTIA matrix (properties or element value): (0,0) = I_z, (1,1) = I_y, (0,1) = J
//


#if !defined(KRATOS_BEAM_ELEMENT_INCLUDED )
#define  KRATOS_BEAM_ELEMENT_INCLUDED



// System includes


// External includes


// Project includes
#include "includes/serializer.h"
#include "includes/element.h"
#include "includes/ublas_interface.h"
#include "includes/variables.h"
#include "includes/constitutive_law.h"


namespace Kratos
{

class BeamElement : public Element
{

    typedef GeometryData::IntegrationMethod IntegrationMethod;

private:
    ///@name Member Variables

    Matrix mInitialDisp;
    Matrix mInitialRot; // mInitialRot and mInitialDisp are used to account for the stress-free reactivation
    Vector mPreForces; // mPreForces is used to prescribe the PRESTRESS for beam element (global nodal forces)
    Vector mCurrentForces; // global nodal forces K*u, updated when the RHS is computed

    double mArea;                            // cross section area
    double mInertia_x;                       // torsional constant J
    double mInertia_y;                       // moment of inertia about local y (bending in the x-z plane)
    double mInertia_z;                       // moment of inertia about local z (bending in the x-y plane)


    void CalculateSectionProperties();

    /// AREA, INERTIA_X (torsion), INERTIA_Y, INERTIA_Z, with fallback to the legacy inputs
    void ReadSectionProperties(double& rArea, double& rInertia_x, double& rInertia_y, double& rInertia_z) const;

    /// Reference (stress-free) geometry, computed on the fly from X0 + mInitialDisp:
    /// rLocalAxes 3x3 (columns = local axes e1, e2, e3), rNodalCoordinates t_i = s_i / L, rLength = L.
    /// Throws if the element is not straight or the middle node is not between the end nodes.
    void CalculateReferenceGeometry(Matrix& rLocalAxes, Vector& rNodalCoordinates, double& rLength) const;

    void CalculateLocalMatrix(Matrix& LocalMatrix, bool IncludeRotationalStiffness) const;

    void CalculateTransformationMatrix(Matrix& Rotation) const;

    void CalculateDistributedLoad(const Matrix& rLocalAxes, array_1d<double, 3>& rLocalLoad) const;

    void CalculateLocalBodyForce(Vector& rLocalBody) const;

    void GetCurrentDisplacementVector(Vector& rDisplacement) const;

    /// Polynomial coefficients (in t = s/L) of the shape functions for the given nodal coordinates:
    /// rHermite  2n x 2n, columns = Hermite functions for the dofs (w_i, dw/dt_i)
    /// rLagrange n x n,   columns = Lagrange functions
    void CalculateInterpolationCoefficients(const Vector& rNodalCoordinates, Matrix& rHermite, Matrix& rLagrange) const;

    void CalculateShapeFunctions(const double t, const Matrix& rHermite, const Matrix& rLagrange,
                                 Vector& La, Vector& dLa,
                                 Vector& Hv, Vector& Hs, Vector& d2Hv, Vector& d2Hs) const;

    /// Section forces at the integration points, on the section face whose outward normal is
    /// the local +x axis: forces (N, Vy, Vz) and moments (T, My, Mz), in local or global axes
    void CalculateSectionForces(std::vector<array_1d<double, 3> >& rForces,
                                std::vector<array_1d<double, 3> >& rMoments,
                                bool GlobalAxes) const;

    static double EvaluatePolynomial(const Matrix& rCoefficients, const unsigned int Column,
                                     const double t, const unsigned int Derivative);

public:

    KRATOS_CLASS_POINTER_DEFINITION(BeamElement);

    /// Default constructor.
    BeamElement(IndexType NewId, GeometryType::Pointer pGeometry);
    BeamElement(IndexType NewId, GeometryType::Pointer pGeometry,  PropertiesType::Pointer pProperties);

    /// Constructor for 2-node beam
    BeamElement(IndexType NewId, GeometryType::PointType::Pointer pNode1,
        GeometryType::PointType::Pointer pNode2, PropertiesType::Pointer pProperties);

    /// Destructor.
    ~BeamElement() override;

    Element::Pointer Create(IndexType NewId, NodesArrayType const& ThisNodes,  PropertiesType::Pointer pProperties) const final;

    Element::Pointer Create(IndexType NewId, GeometryType::Pointer pGeom, PropertiesType::Pointer pProperties) const final;

    void Initialize(const ProcessInfo& rCurrentProcessInfo) final;

    void ResetConstitutiveLaw() final;

    void CalculateLocalSystem(MatrixType& rLeftHandSideMatrix, VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) final;

    void CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo) final;

    void CalculateRightHandSide(VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) final;

    void EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const final;

    void GetDofList(DofsVectorType& ElementalDofList, const ProcessInfo& CurrentProcessInfo) const final;

    void InitializeSolutionStep(const ProcessInfo& CurrentProcessInfo) final;

    void FinalizeSolutionStep(const ProcessInfo& CurrentProcessInfo) final;

    void CalculateMassMatrix(MatrixType& rMassMatrix, const ProcessInfo& rCurrentProcessInfo) final;

    void CalculateDampingMatrix(MatrixType& rDampMatrix, const ProcessInfo& rCurrentProcessInfo) final;

    void CalculateRHS(Vector& rRightHandSideVector);

    void CalculateLHS(Matrix& rLeftHandSideMatrix);

    void CalculateAll(MatrixType& rLeftHandSideMatrix, VectorType& rRightHandSideVector,
                      const ProcessInfo& rCurrentProcessInfo,
                      bool CalculateStiffnessMatrixFlag,
                      bool CalculateResidualVectorFlag);

    void GetValuesVector(Vector& values, int Step) const final;
    void GetFirstDerivativesVector(Vector& values, int Step) const final;
    void GetSecondDerivativesVector(Vector& values, int Step) const final;

    using Element::SetValuesOnIntegrationPoints;

    void SetValuesOnIntegrationPoints(const Variable<Vector>& rVariable,
                                      const std::vector<Vector>& rValues,
                                      const ProcessInfo& rCurrentProcessInfo ) final;

    // keep the remaining base-class overloads visible
    using Element::CalculateOnIntegrationPoints;

    /// NORMAL_FORCE, AXIAL_FORCE: N (positive = tension); identical in this linear element
    /// BENDING_MOMENT: resultant bending moment sqrt(My^2 + Mz^2)
    void CalculateOnIntegrationPoints(const Variable<double>& rVariable,
                                      std::vector<double>& rValues,
                                      const ProcessInfo& rCurrentProcessInfo) final;

    /// FORCE:  section force vector in GLOBAL axes   (local: N, Vy, Vz)
    /// MOMENT: section moment vector in GLOBAL axes  (local: T, My, Mz)
    void CalculateOnIntegrationPoints(const Variable<array_1d<double,3> >& rVariable,
                                      std::vector< array_1d<double,3> >& Output,
                                      const ProcessInfo& rCurrentProcessInfo) final;

    /// STRESSES: global nodal forces K*u;  PRESTRESS, INSITU_STRESS: prescribed nodal forces
    void CalculateOnIntegrationPoints(const Variable<Vector>& rVariable,
                                      std::vector<Vector>& Output,
                                      const ProcessInfo& rCurrentProcessInfo) final;

    IntegrationMethod GetIntegrationMethod() const final;

    //************************************************************************************
    //************************************************************************************
    /**
     * This function provides the place to perform checks on the completeness of the input.
     * It is designed to be called only once (or anyway, not often) typically at the beginning
     * of the calculations, so to verify that nothing is missing from the input
     * or that no common error is found.
     * @param rCurrentProcessInfo
     */
    int Check(const ProcessInfo& rCurrentProcessInfo) const final;

    /**
     * Turn back information as a string.
     */
    std::string Info() const final
    {
        return "BeamElement";
    }

    /**
     * Print information about this object.
     */
    void PrintInfo(std::ostream& rOStream) const final
    {
        rOStream << "BeamElement #" << Id();
    }

    /**
     * Print object's data.
     */
    void PrintData(std::ostream& rOStream) const final
    {
        Element::PrintData(rOStream);
    }

    ///@name Serialization
    ///@{
    friend class Serializer;

    // A private default constructor necessary for serialization
    BeamElement() {};

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Element );
        rSerializer.save("InitialDisp", mInitialDisp);
        rSerializer.save("InitialRot", mInitialRot);
        rSerializer.save("PreForces", mPreForces);
        rSerializer.save("CurrentForces", mCurrentForces);
        rSerializer.save("Area", mArea);
        rSerializer.save("Inertia_x", mInertia_x);
        rSerializer.save("Inertia_y", mInertia_y);
        rSerializer.save("Inertia_z", mInertia_z);
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Element );
        rSerializer.load("InitialDisp", mInitialDisp);
        rSerializer.load("InitialRot", mInitialRot);
        rSerializer.load("PreForces", mPreForces);
        rSerializer.load("CurrentForces", mCurrentForces);
        rSerializer.load("Area", mArea);
        rSerializer.load("Inertia_x", mInertia_x);
        rSerializer.load("Inertia_y", mInertia_y);
        rSerializer.load("Inertia_z", mInertia_z);
    }

    ///@}

}; // Class BeamElement

} // Namespace Kratos.


#endif
