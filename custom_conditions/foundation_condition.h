//
//   Project Name:        KratosStructuralApplication
//   Last Modified by:    $Author: nagel $
//   Date:                $Date: 2007-10-16 12:48:37 $
//
//
#if !defined(KRATOS_FOUNDATION_CONDITION_H_INCLUDED )
#define  KRATOS_FOUNDATION_CONDITION_H_INCLUDED

// External includes

// Project includes
#include "includes/element.h"
#include "includes/condition.h"

namespace Kratos
{
    /**
     * Contact link element for 3D contact problems.
     * This condition links two contact surfaces (one master and
     * one slave element) to a condition which may be assembled
     * at once by the builder.
     * Within this condition all system contribution with regard to
     * the gap function, the contact stress, the normal vectors
     * and their linearizations are calculated.
     */
    class FoundationCondition : public Condition
    {
        public:
            // Counted pointer of FoundationCondition
            KRATOS_CLASS_POINTER_DEFINITION(FoundationCondition);

            #ifdef SD_APP_FORWARD_COMPATIBILITY
            typedef Point PointType;
            #else
            typedef Point<3> PointType;
            #endif

            /**
             * Default constructor.
             */
            FoundationCondition();
            FoundationCondition( IndexType NewId, GeometryType::Pointer pGeometry);

            FoundationCondition( IndexType NewId, GeometryType::Pointer pGeometry,
                           PropertiesType::Pointer pProperties);

            FoundationCondition( IndexType NewId, GeometryType::Pointer pGeometry,
                                 PropertiesType::Pointer pProperties,
                                 Element::Pointer& soilElement,
                                 Element::Pointer& FoundationElement,
                                 PointType& SoilLocalPoint, PointType& rFoundationLocalPoint);

            /**
             * Destructor.
             */
            virtual ~FoundationCondition();

            /**
             * Operations.
             */



            Condition::Pointer Create( IndexType NewId,
                                       NodesArrayType const& ThisNodes,
                                       PropertiesType::Pointer pProperties) const;

            Condition::Pointer Create( IndexType NewId,
                                       GeometryType::Pointer pGeom,
                                       PropertiesType::Pointer pProperties) const;

            /**
             * Calculates the local system contributions for this contact element
             */
            void CalculateLocalSystem( MatrixType& rLeftHandSideMatrix,
                                       VectorType& rRightHandSideVector,
                                       const ProcessInfo& rCurrentProcessInfo);

            void CalculateRightHandSide( VectorType& rRightHandSideVector,
                                         const ProcessInfo& rCurrentProcessInfo);
//          void DampMatrix(MatrixType& rDampMatrix, const ProcessInfo& rCurrentProcessInfo);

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


            PointType mFoundationLocalPoint;
            PointType mSoilLocalPoint;
            Element::Pointer mpFoundationElement;
            Element::Pointer mpSoilElement;
          PointType mFoundationGlobalPoint;
            PointType mSoilGlobalPoint;
//            Vector mTPileGlobalVector;
///     int iSoilIntegrationPointIndex;

/*    void CalculateAndAdd_RHS( Vector& rRightHandSideVector,
            const Vector& NSoil,
            const Vector& NPile,
            const Vector& vPileNorm,
            const Matrix& T,
            const Vector& tangentialStresses,
            double Gap,
            double normalStress,
////      double SoilIntegrationWeight,
            double dASoil,
    double friction_coeff);

     Vector GetRelativTangentialVelocity(Matrix& T);

     Vector GetRelativVelocity();

            void UpdateTipLocalPoint( );
          PointType& GlobalCoordinatesSoil(Element::Pointer tip_soilElements, PointType& rResult, PointType const& LocalCoordinates);
          PointType& GlobalCoordinatesPile(Element::Pointer FoundationElements, PointType& rResult, PointType const& LocalCoordinates);*/
       //   Vector& GlobalCoordinatesTPileVector(Element::Pointer FoundationElements, Vector& rResult, PointType const& LocalCoordinates);
    }; // Class FoundationCondition
}  // namespace Kratos.


#endif // KRATOS_PILE_CONDITION_H_INCLUDED defined

