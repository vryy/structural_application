//
//   Project Name:        KratosStructuralApplication
//   Last Modified by:    $Author: nagel $
//   Date:                $Date: 2007-10-16 12:48:37 $
//
//
#if !defined(KRATOS_TIP_CONDITION_H_INCLUDED )
#define  KRATOS_TIP_CONDITION_H_INCLUDED

// External includes

// Project includes
#include "includes/element.h"
#include "includes/condition.h"

namespace Kratos
{

/**
 * Tip condition to tie the pile to the ground
 */
class TipCondition : public Condition
{
    public:
        // Counted pointer of TipCondition
        KRATOS_CLASS_POINTER_DEFINITION(TipCondition);

        typedef Condition               BaseType;
        typedef BaseType::GeometryType  GeometryType;
        typedef BaseType::NodeType      NodeType;
        typedef NodeType::PointType     PointType;

        /**
         * Default constructor.
         */
        TipCondition();
        TipCondition( IndexType NewId, GeometryType::Pointer pGeometry);

        TipCondition( IndexType NewId, GeometryType::Pointer pGeometry,
                       PropertiesType::Pointer pProperties
                     );

        TipCondition( IndexType NewId, GeometryType::Pointer pGeometry,
                      PropertiesType::Pointer pProperties,
                      Element::Pointer tip_soilElement,
                      Element::Pointer TipElement,
                      PointType& rTipSoilLocalPoint, PointType& rTipLocalPoint);

        /**
         * Destructor.
         */
        virtual ~TipCondition();

        /**
         * Operations.
         */

        Condition::Pointer Create( IndexType NewId,
                                   NodesArrayType const& ThisNodes,
                                   PropertiesType::Pointer pProperties) const;

        /**
         * Calculates the local system contributions for this contact element
         */
        void CalculateLocalSystem( MatrixType& rLeftHandSideMatrix,
                                   VectorType& rRightHandSideVector,
                                   const ProcessInfo& rCurrentProcessInfo);

        void CalculateRightHandSide( VectorType& rRightHandSideVector,
                                     const ProcessInfo& rCurrentProcessInfo);

        void CalculateDampingMatrix( MatrixType& rDampMatrix,
                                     const ProcessInfo& rCurrentProcessInfo);

        void EquationIdVector( EquationIdVectorType& rResult,
                               const ProcessInfo& rCurrentProcessInfo) const;

        void GetDofList( DofsVectorType& ConditionalDofList,
                         const ProcessInfo& CurrentProcessInfo) const;

        void Initialize(const ProcessInfo& CurrentProcessInfo);
        /**
         * Turn back information as a string.
         * (DEACTIVATED)
         */
        //std::string Info();

        /**
         * Print information about this object.
         * (DEACTIVATED)
         */
        //virtual void PrintInfo(std::ostream& rOStream) const;

        /**
         * Print object's data.
         * (DEACTIVATED)
         */
        //virtual void PrintData(std::ostream& rOStream) const;

    protected:


    private:

        friend class Serializer;

        virtual void save ( Serializer& rSerializer ) const
        {
        rSerializer.save ( "name", "TipCondition" );
        KRATOS_SERIALIZE_SAVE_BASE_CLASS ( rSerializer, Condition )
        }

        virtual void load ( Serializer& rSerializer )
        {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS ( rSerializer, Condition )
        }

        void CalculateAll( MatrixType& rLeftHandSideMatrix,
                           VectorType& rRightHandSideVector,
                           const ProcessInfo& rCurrentProcessInfo,
                           bool CalculateStiffnessMatrixFlag,
                           bool CalculateResidualVectorFlag);


        PointType mTipLocalPoint;
        PointType mTipSoilLocalPoint;
        Element::Pointer mpTipElement;
        Element::Pointer mpTipSoilElement;
        PointType mTipGlobalPoint;
        PointType mTipSoilGlobalPoint;
//            Vector mTPileGlobalVector;
///     int iSoilIntegrationPointIndex;

    }; // Class TipCondition
}  // namespace Kratos.

#endif // KRATOS_TIP_CONDITION_H_INCLUDED defined

