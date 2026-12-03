
//   Project Name:        Kratos
//   Last Modified by:    $Author: nelson, hbui $
//   Date:                $Date: 2008-12-10 11:10:16 $
//   Revision:            $Revision: 1.2 $
//
//   Euler-Bernoulli beam element for 2-node (Line3D2) and 3-node (Line3D3) geometries.
//
//   Local axes: x along the beam segment (pointing away from node 0), y and z the section axes.
//   Local dofs per node: (u, v, w, theta_x, theta_y, theta_z), with
//       theta_z =  dv/dx,   theta_y = -dw/dx   (Bernoulli kinematics)
//   Formulation:
//       2 nodes: one straight segment, exact Euler-Bernoulli stiffness (cubic Hermite bending,
//                linear axial displacement and twist).
//       3 nodes: two straight segments, node 0 -> node 2 (middle) -> node 1, each as above,
//                assembled into one 18-dof element. The element may be curved; a curved member
//                is represented by straight segments between its nodes, which converges with
//                second order as the mesh is refined.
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

    /// Reference (stress-free) nodal positions X0 + mInitialDisp
    void GetReferencePositions(std::vector<array_1d<double, 3> >& rX) const;

    /// 1 segment for 2 nodes, 2 segments (0 -> 2, 2 -> 1) for 3 nodes
    unsigned int NumberOfSegments() const { return (GetGeometry().size() == 3) ? 2 : 1; }

    void GetSegmentNodes(const unsigned int Segment, unsigned int& rNodeA, unsigned int& rNodeB) const;

    /// Length and local axes (3x3, columns = e1, e2, e3) of the straight segment from rXa to rXb
    void CalculateSegmentGeometry(const array_1d<double, 3>& rXa, const array_1d<double, 3>& rXb,
                                  Matrix& rLocalAxes, double& rLength) const;

    /// Exact 12x12 local stiffness of a straight Euler-Bernoulli segment of length L
    void CalculateSegmentLocalStiffness(const double L, bool IncludeRotationalStiffness, Matrix& rK) const;

    /// Consistent 12-vector of local nodal loads of a uniform local load per unit length
    void CalculateSegmentLocalLoad(const double L, const array_1d<double, 3>& rLocalLoad, Vector& rF) const;

    /// Element stiffness in global axes (6n x 6n), assembled from the segments
    void CalculateGlobalStiffness(Matrix& rK, bool IncludeRotationalStiffness) const;

    /// Distributed load per unit length in global axes: A * (rho * g + b)
    void CalculateDistributedLoad(array_1d<double, 3>& rGlobalLoad) const;

    /// Consistent nodal body forces in global axes (6n)
    void CalculateGlobalBodyForce(Vector& rGlobalBody) const;

    void GetCurrentDisplacementVector(Vector& rDisplacement) const;

    /// Section forces at the integration points, on the section face whose outward normal is
    /// the local +x axis: forces (N, Vy, Vz) and moments (T, My, Mz), in local or global axes
    void CalculateSectionForces(std::vector<array_1d<double, 3> >& rForces,
                                std::vector<array_1d<double, 3> >& rMoments,
                                bool GlobalAxes) const;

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
