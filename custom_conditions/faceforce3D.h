/* *********************************************************
*
*   Project Name:        KratosStructuralApplication
*   Last Modified by:    $Author: janosch $
*   Date:                $Date: 2008-01-29 13:07:22 $
*
* ***********************************************************/

#if !defined(KRATOS_FACEFORCE3D_H_INCLUDED )
#define  KRATOS_FACEFORCE3D_H_INCLUDED

// System includes

// External includes

// Project includes
#include "includes/condition.h"


namespace Kratos
{

/// Define a distributed load condition on face in 3D. The load will be interpolated by nodal load, defined via FACE_LOAD.
class KRATOS_API(STRUCTURAL_APPLICATION) FaceForce3D : public Condition
{
public:

    // Counted pointer of FaceForce3D
    KRATOS_CLASS_POINTER_DEFINITION( FaceForce3D );

    // Constructor void
    FaceForce3D();

    // Constructor using an array of nodes
    FaceForce3D( IndexType NewId, GeometryType::Pointer pGeometry );

    // Constructor using an array of nodes with properties
    FaceForce3D( IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties );

    // Destructor
    ~FaceForce3D() override;

    // Name Operations

    Condition::Pointer Create(
        IndexType NewId,
        NodesArrayType const& ThisNodes,
        PropertiesType::Pointer pProperties ) const final;

    Condition::Pointer Create(
        IndexType NewId,
        GeometryType::Pointer pGeom,
        PropertiesType::Pointer pProperties ) const final;

    IntegrationMethod GetIntegrationMethod() const final;

    void EquationIdVector(
        EquationIdVectorType& rResult,
        const ProcessInfo& rCurrentProcessInfo ) const final;

    void GetDofList(
        DofsVectorType& ElementalDofList,
        const ProcessInfo& rCurrentProcessInfo ) const final;

    void CalculateRightHandSide(
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo ) final;

    void CalculateLocalSystem(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo ) final;

    void CalculateMassMatrix(
        MatrixType& rMassMatrix,
        const ProcessInfo& rCurrentProcessInfo ) final;

    void CalculateDampingMatrix(
        MatrixType& rDampingMatrix,
        const ProcessInfo& rCurrentProcessInfo ) final;

    void GetValuesVector(
        Vector& values,
        int Step = 0 ) const final;

    void GetFirstDerivativesVector(
        Vector& values,
        int Step = 0 ) const final;

    void GetSecondDerivativesVector(
        Vector& values,
        int Step = 0 ) const final;

    /**
     * This function provides the place to perform checks on the completeness of the input.
     * It is designed to be called only once (or anyway, not often) typically at the beginning
     * of the calculations, so to verify that nothing is missing from the input
     * or that no common error is found.
     * @param rCurrentProcessInfo
     */
    int Check( const ProcessInfo& rCurrentProcessInfo ) const final;

    ///@}
    ///@name Input and output
    ///@{

    /// Turn back information as a string.
    std::string Info() const override
    {
        return "FaceForce";
    }

    /// Print information about this object.
    void PrintInfo(std::ostream& rOStream) const override
    {
        rOStream << Info() << " #" << Id();
    }

    /// Print object's data.
    void PrintData(std::ostream& rOStream) const override
    {
        Condition::PrintData(rOStream);
    }

protected:


private:
    ///@name Static Member Variables

    /// privat variables


    // privat name Operations

    void CalculateAll(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo,
        bool CalculateStiffnessMatrixFlag,
        bool CalculateResidualVectorFlag );

    void CalculateAndSubKp(
        Matrix& K,
        array_1d<double, 3>& ge,
        array_1d<double, 3>& gn,
        const Matrix& DN_De,
        const Vector& N,
        double pressure,
        double weight );

    void MakeCrossMatrix(
        BoundedMatrix<double, 3, 3>& M,
        array_1d<double, 3>& U );

    void CrossProduct(
        array_1d<double, 3>& cross,
        array_1d<double, 3>& a,
        array_1d<double, 3>& b );

    void SubtractMatrix(
        MatrixType& Destination,
        BoundedMatrix<double, 3, 3>& InputMatrix,
        int InitialRow,
        int InitialCol );

    void ExpandReducedMatrix(
        Matrix& Destination,
        Matrix& ReducedMatrix );

    void CalculateAndAdd_PressureForce(
        VectorType& residualvector,
        const Vector& N,
        const array_1d<double, 3>& v3,
        double pressure,
        double weight,
        const ProcessInfo& rCurrentProcessInfo );

    ///@}
    ///@name Serialization
    ///@{

    friend class Serializer;

    // A private default constructor necessary for serialization

    void save( Serializer& rSerializer ) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS( rSerializer, Condition );
    }

    void load( Serializer& rSerializer ) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS( rSerializer, Condition );
    }

}; // class FaceForce3D.

} // namespace Kratos.

#endif // KRATOS_FACEFORCE3D_H_INCLUDED  defined
