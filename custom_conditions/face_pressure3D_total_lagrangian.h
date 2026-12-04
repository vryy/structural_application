/* *********************************************************
*
*   Project Name:        KratosStructuralApplication
*   Last Modified by:    $Author: janosch $
*   Date:                $Date: 2008-10-23 12:26:25 $
*
* ***********************************************************/

#if !defined(KRATOS_FACE_PRESSURE3D_TOTAL_LAGRANGIAN_H_INCLUDED )
#define  KRATOS_FACE_PRESSURE3D_TOTAL_LAGRANGIAN_H_INCLUDED

// System includes

// External includes

// Project includes
#include "includes/condition.h"

namespace Kratos
{

class FacePressure3DTotalLagrangian
    : public Condition
{
public:

    // Counted pointer of FacePressure3DTotalLagrangian
    KRATOS_CLASS_POINTER_DEFINITION( FacePressure3DTotalLagrangian );


    // Constructor void
    FacePressure3DTotalLagrangian();

    // Constructor using an array of nodes
    FacePressure3DTotalLagrangian( IndexType NewId, GeometryType::Pointer pGeometry );

    // Constructor using an array of nodes with properties
    FacePressure3DTotalLagrangian( IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties );

    // Destructor
    virtual ~FacePressure3DTotalLagrangian();


    // Name Operations

    Condition::Pointer Create(
        IndexType NewId,
        NodesArrayType const& ThisNodes,
        PropertiesType::Pointer pProperties ) const override;

    Condition::Pointer Create(
        IndexType NewId,
        GeometryType::Pointer pGeom,
        PropertiesType::Pointer pProperties ) const override;

    void EquationIdVector(
        EquationIdVectorType& rResult,
        const ProcessInfo& rCurrentProcessInfo ) const override;

    void GetDofList(
        DofsVectorType& ElementalDofList,
        const ProcessInfo& rCurrentProcessInfo ) const override;

    void CalculateRightHandSide(
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo ) override;

    void CalculateLocalSystem(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo ) override;

    void CalculateMassMatrix(
        MatrixType& rMassMatrix,
        const ProcessInfo& rCurrentProcessInfo ) override;

    void CalculateDampingMatrix(
        MatrixType& rDampingMatrix,
        const ProcessInfo& rCurrentProcessInfo ) override;

    void GetValuesVector(
        Vector& values,
        int Step = 0 ) const override;

    void GetFirstDerivativesVector(
        Vector& values,
        int Step = 0 ) const override;

    void GetSecondDerivativesVector(
        Vector& values,
        int Step = 0 ) const override;

    /**
      * This function provides the place to perform checks on the completeness of the input.
      * It is designed to be called only once (or anyway, not often) typically at the beginning
      * of the calculations, so to verify that nothing is missing from the input
      * or that no common error is found.
      * @param rCurrentProcessInfo
      */
    int Check( const ProcessInfo& rCurrentProcessInfo ) const override;

    std::string Info() const override
    {
        return "FacePressureTotalLagrangian";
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

    void save( Serializer& rSerializer ) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS( rSerializer, Condition );
    }

    void load( Serializer& rSerializer ) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS( rSerializer, Condition );
    }

}; // class FacePressure3DTotalLagrangian.

} // namespace Kratos.

#endif // KRATOS_FACE_PRESSURE3D_TOTAL_LAGRANGIAN_H_INCLUDED  defined
