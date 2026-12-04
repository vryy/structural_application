/* *********************************************************
*
*   Project Name:        KratosStructuralApplication
*   Last Modified by:    $Author: hbui $
*   Date:                $Date: 22 Feb 2025 $
*
* ***********************************************************/

#if !defined(KRATOS_LINE_PRESSURE_DISTRIBUTED_2D_H_INCLUDED )
#define  KRATOS_LINE_PRESSURE_DISTRIBUTED_2D_H_INCLUDED

// System includes
#include <vector>

// External includes

// Project includes
#include "includes/condition.h"


namespace Kratos
{

/// Define a distributed load condition on line in 2D. The load is computed by pressure (conditional variable PRESSURE) multiplying with the normal vector.
/// The PRESSURE is defined at the integration points
class KRATOS_API(STRUCTURAL_APPLICATION) LinePressureDistributed : public Condition
{
public:

    typedef Condition BaseType;
    typedef BaseType::IntegrationMethod IntegrationMethod;

    // Counted pointer of LinePressureDistributed
    KRATOS_CLASS_POINTER_DEFINITION( LinePressureDistributed );


    // Constructor void
    LinePressureDistributed();

    // Constructor using an array of nodes
    LinePressureDistributed( IndexType NewId, GeometryType::Pointer pGeometry );

    // Constructor using an array of nodes with properties
    LinePressureDistributed( IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties );

    // Destructor
    ~LinePressureDistributed() override;

    IntegrationMethod GetIntegrationMethod() const override;

    Condition::Pointer Create(
        IndexType NewId,
        NodesArrayType const& ThisNodes,
        PropertiesType::Pointer pProperties ) const override;

    Condition::Pointer Create(
        IndexType NewId,
        GeometryType::Pointer pGeom,
        PropertiesType::Pointer pProperties) const override;

    void Initialize(const ProcessInfo& rCurrentProcessInfo) override;

    void EquationIdVector(
        EquationIdVectorType& rResult,
        const ProcessInfo& rCurrentProcessInfo ) const override;

    void GetDofList(
        DofsVectorType& ElementalDofList,
        const ProcessInfo& rCurrentProcessInfo ) const override;

    void SetValuesOnIntegrationPoints(
        const Variable<double>& rVariable,
        const std::vector<double>& rValues,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateOnIntegrationPoints(
        const Variable<array_1d<double, 3> >& rVariable,
        std::vector<array_1d<double, 3> >& rValues,
        const ProcessInfo& rCurrentProcessInfo) override;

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

//    void GetValuesVector(
//        Vector& values,
//        int Step = 0 );

//    void GetFirstDerivativesVector(
//        Vector& values,
//        int Step = 0 );

//    void GetSecondDerivativesVector(
//        Vector& values,
//        int Step = 0 );

    /**
     * This function provides the place to perform checks on the completeness of the input.
     * It is designed to be called only once (or anyway, not often) typically at the beginning
     * of the calculations, so to verify that nothing is missing from the input
     * or that no common error is found.
     * @param rCurrentProcessInfo
     */
    int Check( const ProcessInfo& rCurrentProcessInfo ) const final;

    std::string Info() const final
    {
        return "LinePressureDistributed";
    }

private:

    std::vector<double> mIntegrationPointPressure;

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

    ///@}

}; // class LinePressureDistributed.

} // namespace Kratos.

#endif // KRATOS_LINE_PRESSURE_DISTRIBUTED_2D_H_INCLUDED  defined
