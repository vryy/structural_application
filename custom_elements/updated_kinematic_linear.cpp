/* *********************************************************
 *
 *   Project Name:        KratosStructuralApplication
 *   Modified by:         $Author: hbui $
 *   Date:                $Date: 13 Sep 2023 $
 * ***********************************************************/

// System includes

// External includes

// Project includes
#include "custom_elements/updated_kinematic_linear.h"

namespace Kratos
{
    UpdatedKinematicLinear::UpdatedKinematicLinear( IndexType NewId, GeometryType::Pointer pGeometry )
        : BaseType( NewId, pGeometry )
    {
        //DO NOT ADD DOFS HERE!!!
        //THIS IS THE DEFAULT CONSTRUCTOR
    }

    UpdatedKinematicLinear::UpdatedKinematicLinear( IndexType NewId,
            GeometryType::Pointer pGeometry,  PropertiesType::Pointer pProperties )
        : BaseType( NewId, pGeometry, pProperties )
    {}

    Element::Pointer UpdatedKinematicLinear::Create( IndexType NewId, NodesArrayType const& ThisNodes,  PropertiesType::Pointer pProperties ) const
    {
        return Element::Pointer( new UpdatedKinematicLinear( NewId, GetGeometry().Create( ThisNodes ), pProperties ) );
    }

    Element::Pointer UpdatedKinematicLinear::Create( IndexType NewId, GeometryType::Pointer pGeom, PropertiesType::Pointer pProperties ) const
    {
        return Element::Pointer( new UpdatedKinematicLinear( NewId, pGeom, pProperties ) );
    }

    UpdatedKinematicLinear::~UpdatedKinematicLinear()
    {
    }

    void UpdatedKinematicLinear::CalculateJacobian( GeometryType::JacobiansType& J, const IntegrationMethod ThisIntegrationMethod ) const
    {
        J = GetGeometry().Jacobian( J, ThisIntegrationMethod );
    }

} // Namespace Kratos
