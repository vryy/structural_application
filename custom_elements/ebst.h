/* *********************************************************
 *
 *   Project Name:        KratosStructuralApplication
 *   Last Modified by:    $Author: rrossi $
 *   Date:                $Date: 2008-10-13 07:00:53 $
 *
 * ***********************************************************/

#if !defined(KRATOS_EBST_H_INCLUDED )
#define  KRATOS_EBST_H_INCLUDED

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

class Ebst
    : public Element
{
public:

    // A private default constructor necessary for serialization
    Ebst() {}

    // Counted pointer of Ebst
    KRATOS_CLASS_POINTER_DEFINITION(Ebst);

    // Constructor using an array of nodes
    Ebst(IndexType NewId, GeometryType::Pointer pGeometry);

    // Constructor using an array of nodes with properties
    Ebst(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties);

    // Destructor
    virtual ~Ebst();


    // Name Operations

    Element::Pointer Create(
        IndexType NewId,
        NodesArrayType const& ThisNodes,
        PropertiesType::Pointer pProperties) const override;

    void EquationIdVector(
        EquationIdVectorType& rResult,
        const ProcessInfo& rCurrentProcessInfo) const override;

    void GetDofList(
        DofsVectorType& ElementalDofList,
        const ProcessInfo& rCurrentProcessInfo) const override;

    void Initialize(const ProcessInfo& rCurrentProcessInfo) final;

    void CalculateRightHandSide(
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo) final;

    void CalculateLocalSystem(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo) final;

    void CalculateOnIntegrationPoints(
        const Variable<Matrix>& rVariable,
        std::vector<Matrix>& Output,
        const ProcessInfo& rCurrentProcessInfo) final;

    void CalculateMassMatrix(
        MatrixType& rMassMatrix,
        const ProcessInfo& rCurrentProcessInfo) final;

    void CalculateDampingMatrix(
        MatrixType& rDampingMatrix,
        const ProcessInfo& rCurrentProcessInfo) final;

    void InitializeSolutionStep(const ProcessInfo& CurrentProcessInfo) final;

    void FinalizeSolutionStep(
        const ProcessInfo& rCurrentProcessInfo) final;

    void GetValuesVector(
        Vector& values,
        int Step = 0) const final;

    void GetFirstDerivativesVector(
        Vector& values,
        int Step = 0) const final;

    void GetSecondDerivativesVector(
        Vector& values,
        int Step = 0) const final;

protected:

    virtual void CalculateEquivalentStresses(
        const array_1d<double, 3 > & membrane_strain,
        const array_1d<double, 3 > & bending_strain,
        BoundedMatrix<double, 3, 3 >& Dmat_m,
        BoundedMatrix<double, 3, 3 >& Dmat_f,
        array_1d<double, 3 > & membrane_stress,
        array_1d<double, 3 > & bending_stress,
        double& h_on_h0, //  ratio between current thickness and original thickness h/h0
        const ProcessInfo& rCurrentProcessInfo
    );

    //cartesian derivatives (reference configuration)
    array_1d<double,3> mvxe;
    array_1d<double,3> mvye;
    BoundedMatrix<double, 2,3 > mdcgM; //central element
    BoundedMatrix<double, 2,6 > mdcg1;
    BoundedMatrix<double, 2,6 > mdcg2;
    BoundedMatrix<double, 2,6 > mdcg3;

    BoundedMatrix<double, 4,3 > mstrains; //save the strains

    //area in the reference configuration
    double Area0;
    array_1d<double,3> mK0;

    //vector of constitutive laws across the thickness
    std::vector<ConstitutiveLaw::Pointer> mConstitutiveLawVector;



    ///@name Static Member Variables


    //double GetElementalPressure(
    //	const ProcessInfo& rCurrentProcessInfo);

    virtual bool HasNeighbour(unsigned int index, const Node < 3 > & neighb) const;

    virtual unsigned int NumberOfActiveNeighbours(const WeakPointerVector< Node < 3 > >& neighbs) const;

    virtual void CalculateAll(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo,
        bool CalculateStiffnessMatrixFlag,
        bool CalculateResidualVectorFlag);

    void CalculateCartesianDerOnGauss(
        const double eta1,
        const double eta2,
        const BoundedMatrix<double, 6, 3 >& ms_coord,
        const array_1d<double,3>& vxe,
        const array_1d<double,3>& vye,
        BoundedMatrix<double, 2,2 >& Jinv,
        BoundedMatrix<double, 2,6 >& dcg
    );

    void CalculatePhiG(
        BoundedMatrix<double, 2,3 >& phiG,
        const BoundedMatrix<double, 2, 6 >& dcgG,
        const BoundedMatrix<double, 6, 3 >& ms_coord
    );

    void CalculatePhiM(
        BoundedMatrix<double, 2,3 >& phiM,
        const BoundedMatrix<double, 2, 3 >& dcgM,
        const BoundedMatrix<double, 6, 3 >& ms_coord
    );

    void CalculateAndAdd_MembraneStrain(
        array_1d<double,3>& strain,
        const BoundedMatrix<double, 2,3 >& phiG
    );

    void CalculateAndAdd_MembraneB(
        BoundedMatrix<double, 3, 18 >& B_m,
        const BoundedMatrix<double, 2, 6 >& dcgG,
        const BoundedMatrix<double, 2, 3 >& phiG
    );

    void Calculate_h_ab(
        array_1d<double, 3 >& h_ab,
        const unsigned int alpha,
        const unsigned int beta,
        const BoundedMatrix<double, 2,3 >& phiG1,
        const BoundedMatrix<double, 2,3 >& phiG2,
        const BoundedMatrix<double, 2,3 >& phiG3,
        const BoundedMatrix<double, 2,3 >& dcgM
    );

    void CalculateAndAdd_Membrane_Kg(
        BoundedMatrix<double, 18, 18 >& K,
        const BoundedMatrix<double, 2, 6 >& dcgG1,
        const BoundedMatrix<double, 2, 6 >& dcgG2,
        const BoundedMatrix<double, 2, 6 >& dcgG3,
        const array_1d<double,3>& membrane_stress
    );

    //auxiliary function needed in the calculation of output stresses
    inline array_1d<double,6> VoigtTensorComponents(
        array_1d<double,3>& a,
        array_1d<double,3>& b);

    array_1d<double,3> m_membrane_stress;
    array_1d<double,3> m_bending_stress;

private:

    ///@name Serialization
    ///@{
    friend class Serializer;

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Element );
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Element );
    }
    ///@}

}; // class Ebst.

} // namespace Kratos.

#endif // KRATOS_EBST_H_INCLUDED  defined
