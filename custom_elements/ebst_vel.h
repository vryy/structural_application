/* **********************************************************
 *
 *   KratosStructuralApplication
 *   Last Modified by:    $Author: rrossi $
 *   Date:                $Date: 2008-10-13 07:00:53 $
 *
 * ***********************************************************/


#if !defined(KRATOS_EbstVel_H_INCLUDED )
#define  KRATOS_EbstVel_H_INCLUDED



// System includes


// External includes


// Project includes
#include "includes/serializer.h"
#include "includes/ublas_interface.h"
#include "includes/variables.h"
#include "includes/constitutive_law.h"
#include "custom_elements/ebst.h"


namespace Kratos
{

class EbstVel : public Ebst
{
public:

    // Counted pointer of EbstVel
    KRATOS_CLASS_POINTER_DEFINITION(EbstVel);


    // Constructor using an array of nodes
    EbstVel(IndexType NewId, GeometryType::Pointer pGeometry);

    // Constructor using an array of nodes with properties
    EbstVel(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties);

    // Destructor
    virtual ~EbstVel();


    // Name Operations

    Element::Pointer Create(
        IndexType NewId,
        NodesArrayType const& ThisNodes,
        PropertiesType::Pointer pProperties) const final;

    void EquationIdVector(
        EquationIdVectorType& rResult,
        const ProcessInfo& rCurrentProcessInfo) const final;

    void GetDofList(
        DofsVectorType& ElementalDofList,
        const ProcessInfo& rCurrentProcessInfo) const final;

    void Calculate( const Variable<array_1d<double,3> >& rVariable,
                    array_1d<double,3>& Output,
                    const ProcessInfo& rCurrentProcessInfo) final;

    void Calculate( const Variable<double>& rVariable,
                    double& Output,
                    const ProcessInfo& rCurrentProcessInfo) final;

private:

    ///@}
    ///@name Serialization
    ///@{
    friend class Serializer;
    // A private default constructor necessary for serialization
    EbstVel() {}

    virtual void save(Serializer& rSerializer) const
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer,  Element );
    }

    virtual void load(Serializer& rSerializer)
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer,  Element );
    }


}; // class KRATOS_EbstVel_H_INCLUDED.

} // namespace Kratos.

#endif // KRATOS_MEMBRANE_BEPPE_ELEMENT_H_INCLUDED  defined 
