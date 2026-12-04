//
//   Project Name:        KratosStructuralApplication
//   Last Modified by:    $Author: hbui $
//   Date:                $Date: 22 Jan 17 $
//
//
#if !defined(KRATOS_EMBEDDED_POINT_PENALTY_TYING_CONDITION_H_INCLUDED )
#define  KRATOS_EMBEDDED_POINT_PENALTY_TYING_CONDITION_H_INCLUDED


// External includes

// Project includes
#include "includes/element.h"
#include "includes/condition.h"

namespace Kratos
{
    /**
     */
    class EmbeddedPointPenaltyTyingCondition : public Condition
    {
        public:
            // Counted pointer of EmbeddedPointPenaltyTyingCondition
            KRATOS_CLASS_POINTER_DEFINITION(EmbeddedPointPenaltyTyingCondition);

            #ifdef SD_APP_FORWARD_COMPATIBILITY
            typedef Point PointType;
            #else
            typedef Point<3> PointType;
            #endif

            /**
             * Default constructor.
             */
            EmbeddedPointPenaltyTyingCondition();
            EmbeddedPointPenaltyTyingCondition( IndexType NewId, GeometryType::Pointer pGeometry);
            EmbeddedPointPenaltyTyingCondition( IndexType NewId,
                          GeometryType::Pointer pGeometry,
                          Element::Pointer pMasterElement,
                          Element::Pointer pSlaveElement,
                          PointType& rMasterLocalPoint,
                          PointType& rSlaveLocalPoint );

            /**
             * Destructor.
             */
            virtual ~EmbeddedPointPenaltyTyingCondition();

            /**
             * Operations.
             */

            Condition::Pointer Create( IndexType NewId,
                                       GeometryType::Pointer pGeometry,
                                       Element::Pointer pMasterElement,
                                       Element::Pointer pSlaveElement,
                                       PointType& rMasterLocalPoint,
                                       PointType& rSlaveLocalPoint ) const;

            /**
             * Calculates the local system contributions for this contact element
             */
            void CalculateLocalSystem( MatrixType& rLeftHandSideMatrix,
                                       VectorType& rRightHandSideVector,
                                       const ProcessInfo& rCurrentProcessInfo);

            void CalculateRightHandSide( VectorType& rRightHandSideVector,
                                         const ProcessInfo& rCurrentProcessInfo);

            void EquationIdVector( EquationIdVectorType& rResult,
                                   const ProcessInfo& rCurrentProcessInfo) const;

            void GetDofList( DofsVectorType& ConditionalDofList,
                             const ProcessInfo& CurrentProcessInfo) const;


            void Initialize(const ProcessInfo& rCurrentProcessInfo);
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


            PointType mSlaveLocalPoint; //mTipLocalPoint;
            PointType mMasterLocalPoint; //mTipSoilLocalPoint;
            Element::Pointer mpSlaveElement; //mpTipElement;
            Element::Pointer mpMasterElement; //mpTipSoilElement;

    }; // Class EmbeddedPointPenaltyTyingCondition
}  // namespace Kratos.


#endif // KRATOS_EMBEDDED_POINT_PENALTY_TYING_CONDITION_H_INCLUDED defined

