/* *********************************************************
 *
 *   Project Name:        KratosStructuralApplication
 *   Created by:          $Author: hbui $
 *   Date:                $Date: 14 Feb 2022 $
 *
 * ***********************************************************/

// System includes


// External includes

// Project includes
#include "custom_elements/kinematic_linear_axisymmetric.h"
#include "custom_utilities/sd_math_utils.h"

//#define ENABLE_DEBUG_CONSTITUTIVE_LAW

namespace Kratos
{
    KinematicLinearAxisymmetric::KinematicLinearAxisymmetric( IndexType NewId, GeometryType::Pointer pGeometry )
        : BaseType( NewId, pGeometry )
    {
        //DO NOT ADD DOFS HERE!!!
        //THIS IS THE DEFAULT CONSTRUCTOR
    }

    KinematicLinearAxisymmetric::KinematicLinearAxisymmetric( IndexType NewId,
            GeometryType::Pointer pGeometry,  PropertiesType::Pointer pProperties )
        : BaseType( NewId, pGeometry, pProperties )
    {}

    Element::Pointer KinematicLinearAxisymmetric::Create( IndexType NewId, NodesArrayType const& ThisNodes,  PropertiesType::Pointer pProperties ) const
    {
        return Element::Pointer( new KinematicLinearAxisymmetric( NewId, GetGeometry().Create( ThisNodes ), pProperties ) );
    }

    Element::Pointer KinematicLinearAxisymmetric::Create( IndexType NewId, GeometryType::Pointer pGeom, PropertiesType::Pointer pProperties ) const
    {
        return Element::Pointer( new KinematicLinearAxisymmetric( NewId, pGeom, pProperties ) );
    }

    KinematicLinearAxisymmetric::~KinematicLinearAxisymmetric()
    {
    }

    void KinematicLinearAxisymmetric::CalculateBoperator( MatrixType& B_Operator, const Vector& N, const MatrixType& DN_DX ) const
    {
        KRATOS_TRY

        SD_MathUtils<double>::CalculateBaxi( B_Operator, GetGeometry(), N, DN_DX );

        KRATOS_CATCH( "" )
    }

    void KinematicLinearAxisymmetric::CalculateBBaroperator( MatrixType& B_Operator, const MatrixType& DN_DX, const MatrixType& Bdil_bar ) const
    {
        KRATOS_ERROR << "Not yet implemented";
    }

    double KinematicLinearAxisymmetric::GetIntegrationWeight( double Weight, const Vector& N ) const
    {
        // compute r
        double r = 0.0;
        for (std::size_t i = 0; i < GetGeometry().size(); ++i)
        {
            r += N(i) * GetGeometry()[i].X0();
        }

        return Weight * 2*SD_MathUtils<double>::Pi()*r;
    }

} // Namespace Kratos

#undef ENABLE_DEBUG_CONSTITUTIVE_LAW
