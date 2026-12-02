/*
==============================================================================
KratosStructuralApplication
A library based on:
Kratos
A General Purpose Software for Multi-Physics Finite Element Analysis
Version 1.0 (Released on march 05, 2007).

Copyright 2007
Pooyan Dadvand, Riccardo Rossi, Janosch Stascheit, Felix Nagel
pooyan@cimne.upc.edu
rrossi@cimne.upc.edu
janosch.stascheit@rub.de
nagel@sd.rub.de
- CIMNE (International Center for Numerical Methods in Engineering),
Gran Capita' s/n, 08034 Barcelona, Spain
- Ruhr-University Bochum, Institute for Structural Mechanics, Germany


Permission is hereby granted, free  of charge, to any person obtaining
a  copy  of this  software  and  associated  documentation files  (the
"Software"), to  deal in  the Software without  restriction, including
without limitation  the rights to  use, copy, modify,  merge, publish,
distribute,  sublicense and/or  sell copies  of the  Software,  and to
permit persons to whom the Software  is furnished to do so, subject to
the following condition:

Distribution of this code for  any  commercial purpose  is permissible
ONLY BY DIRECT ARRANGEMENT WITH THE COPYRIGHT OWNERS.

The  above  copyright  notice  and  this permission  notice  shall  be
included in all copies or substantial portions of the Software.

THE  SOFTWARE IS  PROVIDED  "AS  IS", WITHOUT  WARRANTY  OF ANY  KIND,
EXPRESS OR  IMPLIED, INCLUDING  BUT NOT LIMITED  TO THE  WARRANTIES OF
MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
IN NO EVENT  SHALL THE AUTHORS OR COPYRIGHT HOLDERS  BE LIABLE FOR ANY
CLAIM, DAMAGES OR  OTHER LIABILITY, WHETHER IN AN  ACTION OF CONTRACT,
TORT  OR OTHERWISE, ARISING  FROM, OUT  OF OR  IN CONNECTION  WITH THE
SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

==============================================================================
*/
//
//   Project Name:        Kratos
//   Last Modified by:    $Author: vladislav $
//   Date:                $Date: 2015-07-28 $
//   Revision:            $Revision: 1.4 $
//
//


#if !defined(KRATOS_STRUCTURAL_APP_TIMOSHENKO_BEAM_ELEMENT_H_INCLUDED )
#define  KRATOS_STRUCTURAL_APP_TIMOSHENKO_BEAM_ELEMENT_H_INCLUDED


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

///@name Kratos Globals
///@{

///@}
///@name Type Definitions
///@{

///@}
///@name  Enum's
///@{

///@}
///@name  Functions
///@{

///@}
///@name Kratos Classes
///@{

/// Short class definition.
/** Detail class definition.
 */

class TimoshenkoBeamElement : public Element
{

public:
    ///@name Type Definitions
    ///@{
    typedef GeometryData::IntegrationMethod IntegrationMethod;

    typedef ConstitutiveLaw ConstitutiveLawType;

    typedef ConstitutiveLawType::Pointer ConstitutiveLawPointerType;

    KRATOS_CLASS_POINTER_DEFINITION( TimoshenkoBeamElement );

    ///@}
    ///@name Life Cycle
    ///@{

    // A private default constructor necessary for serialization
    TimoshenkoBeamElement()
    {
    }

    /// Default constructor.
    TimoshenkoBeamElement( IndexType NewId, GeometryType::Pointer pGeometry );
    TimoshenkoBeamElement( IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties );

    /// Destructor.
    ~TimoshenkoBeamElement() override;

    ///@}
    ///@name Operators
    ///@{


    ///@}
    ///@name Operations
    ///@{

    /// Full Gauss rule (2 points for 2 nodes, 3 points for 3 nodes): the points at which the
    /// section forces are output. Exact for an L2 projection of the output to the nodes.
    /// The stiffness uses the reduced rule, see GetStiffnessIntegrationMethod().
    IntegrationMethod GetIntegrationMethod() const override;

    Element::Pointer Create( IndexType NewId, GeometryType::Pointer pGeom, PropertiesType::Pointer pProperties ) const override;

    Element::Pointer Create(IndexType NewId, NodesArrayType const& ThisNodes,
                           PropertiesType::Pointer pProperties) const override;

    void Initialize(const ProcessInfo& rCurrentProcessInfo) override;

    void InitializeSolutionStep(const ProcessInfo& CurrentProcessInfo) override;

    void FinalizeSolutionStep(const ProcessInfo& CurrentProcessInfo) override;

    void GetDofList(DofsVectorType& ElementalDofList, const ProcessInfo& CurrntProcessInfo) const override;

    void EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const override;

    void CalculateExternalLoadVector(Matrix& Rotation, Vector& LocalBody, Vector& GlobalBody) const;

    void CalculateTransformationMatrix(Matrix& Rotation, const Vector& TangentialVector) const;

    void CalculateLocalMatrix(Matrix& LocalMatrix) const;

    void CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateLocalSystem(MatrixType& rLeftHandSideMatrix, VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) override;

    // keep the remaining base-class overloads visible (avoids -Woverloaded-virtual hiding)
    using Element::CalculateOnIntegrationPoints;

    /// NORMAL_FORCE, AXIAL_FORCE: N (positive = tension); identical in this linear element
    /// BENDING_MOMENT: resultant bending moment sqrt(My^2 + Mz^2)
    void CalculateOnIntegrationPoints( const Variable<double>& rVariable, std::vector<double>& rValues, const ProcessInfo& rCurrentProcessInfo ) override;

    /// FORCE:  section force vector in GLOBAL axes   (local: N, Vy, Vz)
    /// MOMENT: section moment vector in GLOBAL axes  (local: T, My, Mz)
    /// Both act on the section face whose outward normal is the local +x axis.
    void CalculateOnIntegrationPoints( const Variable<array_1d<double, 3> >& rVariable, std::vector<array_1d<double, 3> >& rValues, const ProcessInfo& rCurrentProcessInfo ) override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    ///@}
    ///@name Access
    ///@{


    ///@}
    ///@name Inquiry
    ///@{


    ///@}
    ///@name Input and output
    ///@{

    /// Turn back information as a string.
    std::string Info() const override
    {
        return "TimoshenkoBeamElement";
    }

    /// Print information about this object.
    void PrintInfo(std::ostream& rOStream) const override
    {
        rOStream << "TimoshenkoBeamElement #" << Id();
    }

    ///@}
    ///@name Friends
    ///@{


    ///@}

protected:
    ///@name Protected static Member Variables
    ///@{


    ///@}
    ///@name Protected member Variables
    ///@{

    ///@}
    ///@name Protected Operators
    ///@{


    ///@}
    ///@name Protected Operations
    ///@{


    ///@}
    ///@name Serialization
    ///@{

    friend class Serializer;

    void save( Serializer& rSerializer ) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS( rSerializer,  Element );
        rSerializer.save( "Area", mArea );
        rSerializer.save( "Area_y", mArea_y );
        rSerializer.save( "Area_z", mArea_z );
        rSerializer.save( "Inertia_x", mInertia_x );
        rSerializer.save( "Inertia_y", mInertia_y );
        rSerializer.save( "Inertia_z", mInertia_z );
        rSerializer.save( "InitialDisp", mInitialDisp );
        rSerializer.save( "InitialRot", mInitialRot );
    }

    void load( Serializer& rSerializer ) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS( rSerializer,  Element );
        rSerializer.load( "Area", mArea );
        rSerializer.load( "Area_y", mArea_y );
        rSerializer.load( "Area_z", mArea_z );
        rSerializer.load( "Inertia_x", mInertia_x );
        rSerializer.load( "Inertia_y", mInertia_y );
        rSerializer.load( "Inertia_z", mInertia_z );
        rSerializer.load( "InitialDisp", mInitialDisp );
        rSerializer.load( "InitialRot", mInitialRot );
    }

    ///@}
    ///@name Protected  Access
    ///@{


    ///@}
    ///@name Protected Inquiry
    ///@{


    ///@}
    ///@name Protected LifeCycle
    ///@{


    ///@}

private:
    ///@name Static Member Variables
    ///@{

    ///@}
    ///@name Member Variables
    ///@{

    double mArea;
    double mArea_y;
    double mArea_z;
    double mInertia_x;
    double mInertia_y;
    double mInertia_z;

    Matrix mInitialDisp;
    Matrix mInitialRot; // mInitialRot and mInitialDisp are used to account for the stress-free reactivation

    ///@}
    ///@name Private Operators
    ///@{

    ///@}
    ///@name Private Operations
    ///@{

    void CalculateSectionProperties();

    void CalculateBoperator( Matrix& B_Operator, const Matrix& DN_DX, const Vector& N ) const;

    void CalculateConstitutiveMatrix( Matrix& C ) const;

    /// Uniformly reduced Gauss rule for the stiffness (1 point for 2 nodes, 2 points for 3 nodes),
    /// which avoids shear locking
    IntegrationMethod GetStiffnessIntegrationMethod() const
    {
        return (GetGeometry().size() == 3) ? IntegrationMethod::GI_GAUSS_2 : IntegrationMethod::GI_GAUSS_1;
    }

    /// K = sum R K_local R^T, integrated with the reduced rule
    void CalculateGlobalStiffnessMatrix( Matrix& rLeftHandSideMatrix ) const;

    void CalculateTangentialVector( Vector& TangentialVector, const Matrix& DN_De ) const;

    void GetCurrentDisplacementVector( Vector& rDisplacement ) const;

    /// Section forces (N, Vy, Vz, T, My, Mz) in local beam axes at the points of
    /// GetIntegrationMethod(), recovered by equilibrium from the nodal forces K*u,
    /// plus the 3x3 local->global rotation (columns = local axes) of each point
    void CalculateSectionForces( std::vector<Vector>& rSectionForces, std::vector<Matrix>& rLocalAxes ) const;

    ///@}
    ///@name Private  Access
    ///@{


    ///@}
    ///@name Private Inquiry
    ///@{


    ///@}
    ///@name Un accessible methods
    ///@{

    /// Assignment operator.
    //TimoshenkoBeamElement& operator=(const TimoshenkoBeamElement& rOther);

    /// Copy constructor.
    //TimoshenkoBeamElement(const TimoshenkoBeamElement& rOther);

    ///@}

}; // Class TimoshenkoBeamElement

///@}
///@name Type Definitions
///@{

///@}
///@name Input and output
///@{

///@}

}  // namespace Kratos.

#endif // KRATOS_STRUCTURAL_APP_TIMOSHENKO_BEAM_ELEMENT_H_INCLUDED defined
