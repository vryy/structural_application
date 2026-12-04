/* *********************************************************
 *
 *   Project Name:        KratosStructuralApplication
 *   Created by :         $Author: hbui $
 *   Date:                $Date: 11 Oct 2023 $
 *
 * ***********************************************************/

// System includes


// External includes

// Project includes
#include "custom_elements/finite_strain_axisymmetric.h"
#include "custom_utilities/sd_math_utils.h"


namespace Kratos
{
    FiniteStrainAxisymmetric::FiniteStrainAxisymmetric( IndexType NewId, GeometryType::Pointer pGeometry )
        : BaseType( NewId, pGeometry )
    {
        //DO NOT ADD DOFS HERE!!!
        //THIS IS THE DEFAULT CONSTRUCTOR
    }

    FiniteStrainAxisymmetric::FiniteStrainAxisymmetric( IndexType NewId,
            GeometryType::Pointer pGeometry,  PropertiesType::Pointer pProperties )
        : BaseType( NewId, pGeometry, pProperties )
    {}

    Element::Pointer FiniteStrainAxisymmetric::Create( IndexType NewId, NodesArrayType const& ThisNodes,  PropertiesType::Pointer pProperties ) const
    {
        return Element::Pointer( new FiniteStrainAxisymmetric( NewId, GetGeometry().Create( ThisNodes ), pProperties ) );
    }

    Element::Pointer FiniteStrainAxisymmetric::Create( IndexType NewId, GeometryType::Pointer pGeom, PropertiesType::Pointer pProperties ) const
    {
        return Element::Pointer( new FiniteStrainAxisymmetric( NewId, pGeom, pProperties ) );
    }

    FiniteStrainAxisymmetric::~FiniteStrainAxisymmetric()
    {
    }

    void FiniteStrainAxisymmetric::CalculateF( Matrix& F, const Matrix& G_Operator, const Matrix& CurrentDisp ) const
    {
        SD_MathUtils<double>::CalculateFaxi(F, G_Operator, CurrentDisp);
    }

    void FiniteStrainAxisymmetric::CalculateB( Matrix& B_Operator, const Vector& N, const Matrix& DN_DX, const Matrix& CurrentDisp ) const
    {
        KRATOS_TRY

        SD_MathUtils<double>::CalculateBaxi( B_Operator, GetGeometry(), N, DN_DX, CurrentDisp );

        KRATOS_CATCH( "" )
    }

    void FiniteStrainAxisymmetric::CalculateG( Matrix& G_Operator, const VectorType& N, const Matrix& DN_DX ) const
    {
        KRATOS_TRY

        SD_MathUtils<double>::CalculateGaxi( G_Operator, GetGeometry(), N, DN_DX );

        KRATOS_CATCH( "" )
    }

    void FiniteStrainAxisymmetric::CalculateG( Matrix& G_Operator, const VectorType& N, const Matrix& DN_DX, const Matrix& CurrentDisp ) const
    {
        KRATOS_TRY

        SD_MathUtils<double>::CalculateGaxi( G_Operator, GetGeometry(), N, DN_DX, CurrentDisp );

        KRATOS_CATCH( "" )
    }

    void FiniteStrainAxisymmetric::CalculateStrain( const Matrix& B, Vector& StrainVector ) const
    {
        KRATOS_TRY

        Matrix InvB(3, 3);
        double DetB;
        MathUtils<double>::InvertMatrix(B, InvB, DetB);

        StrainVector[0] = 0.5 * ( 1.00 - InvB( 0, 0 ) );

        StrainVector[1] = 0.5 * ( 1.00 - InvB( 1, 1 ) );

        StrainVector[2] = -InvB( 0, 1 );

        StrainVector[3] = 0.5 * ( 1.00 - InvB( 2, 2 ) );

        KRATOS_CATCH( "" )
    }

    double FiniteStrainAxisymmetric::GetIntegrationWeight( double Weight, const VectorType& N, const Matrix& CurrentDisp ) const
    {
        // compute r
        double r = 0.0;
        for (std::size_t i = 0; i < GetGeometry().size(); ++i)
        {
            r += N(i) * (GetGeometry()[i].X0() + CurrentDisp(i, 0));
        }

        return Weight * 2*SD_MathUtils<double>::Pi()*r;
    }

} // Namespace Kratos
