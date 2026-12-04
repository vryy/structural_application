//
//   Project Name:        KratosStructuralApplication
//   Last Modified by:    $Author: jelena $
//   Date:                $Date: 2013-10-16 $
//
//
#if !defined(KRATOS_STRUCTURAL_APPLICATION_PILE_KINEMATIC_LINEAR_H_INCLUDED )
#define  KRATOS_STRUCTURAL_APPLICATION_PILE_KINEMATIC_LINEAR_H_INCLUDED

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

    class Pile_Kinematic_Linear : public Condition
    {
        public:
            // Counted pointer of Pile_Kinematic_Linear
            KRATOS_CLASS_POINTER_DEFINITION( Pile_Kinematic_Linear );

            #ifdef SD_APP_FORWARD_COMPATIBILITY
            typedef Point PointType;
            #else
            typedef Point<3> PointType;
            #endif

            /**
             * Default constructor.
             */
            Pile_Kinematic_Linear();
            Pile_Kinematic_Linear( IndexType NewId, GeometryType::Pointer pGeometry );
            Pile_Kinematic_Linear( IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties);

            Pile_Kinematic_Linear( IndexType NewId,
                                   GeometryType::Pointer pGeometry,
                                   PropertiesType::Pointer pProperties,
                                   Element::Pointer soilElement,
                                   Element::Pointer pileElement,
                                   PointType& rSoilLocalPoint,
                                   PointType& rPileLocalPoint,
                                   int SoilIntegrationPointIndex );

            /**
             * Destructor.
             */
            virtual ~Pile_Kinematic_Linear();

            /**
             * Operations.
             */

            void Initialize(const ProcessInfo& rCurrentProcessInfo) final;

            void InitializeSolutionStep(const ProcessInfo& CurrentProcessInfo) final;

            /**
             * Calculates the local system contributions for this contact element
             */
            void CalculateLocalSystem( MatrixType& rLeftHandSideMatrix,
                                       VectorType& rRightHandSideVector,
                                       const ProcessInfo& rCurrentProcessInfo ) final;

            void CalculateRightHandSide( VectorType& rRightHandSideVector,
                                         const ProcessInfo& rCurrentProcessInfo ) final;

            void CalculateDampingMatrix( MatrixType& rDampMatrix,
                                         const ProcessInfo& rCurrentProcessInfo ) final;

            void EquationIdVector( EquationIdVectorType& rResult,
                                   const ProcessInfo& rCurrentProcessInfo ) const final;

            void GetDofList( DofsVectorType& ConditionalDofList,
                             const ProcessInfo& CurrentProcessInfo ) const final;

            /**
             * Turn back information as a string.
             * (DEACTIVATED)
             */
            //std::string Info();

            /**
             * Print information about this object.
             */
            void PrintInfo( std::ostream& rOStream ) const final;

            /**
             * Print object's data.
             */
            void PrintData( std::ostream& rOStream ) const final;

        protected:


        private:

            friend class Serializer;

            void save( Serializer& rSerializer ) const final
            {
                rSerializer.save( "name", "Pile_Kinematic_Linear" );
                KRATOS_SERIALIZE_SAVE_BASE_CLASS( rSerializer, Condition )
            }

            void load( Serializer& rSerializer ) final
            {
                KRATOS_SERIALIZE_LOAD_BASE_CLASS( rSerializer, Condition )
            }

            Vector mvPile;
            Matrix mTPile;

            PointType mPileLocalPoint;
            PointType mSoilLocalPoint;
            Element::ConstPointer mpPileElement;
            Element::ConstPointer mpSoilElement;
            PointType mPileGlobalPoint;
            PointType mSoilGlobalPoint;
//            Vector mTPileGlobalVector;
            int mPileIntegrationPointIndex;

            void CalculateAll( MatrixType& rLeftHandSideMatrix,
                               VectorType& rRightHandSideVector,
                               const ProcessInfo& rCurrentProcessInfo,
                               bool CalculateStiffnessMatrixFlag,
                               bool CalculateResidualVectorFlag );

            void CalculateAndAdd_RHS( Vector& rRightHandSideVector,
                                      const Vector& NSoil,
                                      const Vector& NPile,
                                      const Vector& vPileNorm,
                                      const Matrix& T,
                                      const Vector& tangentialStresses,
                                      double Gap,
                                      double normalStress,
                                      double SoilIntegrationWeight,
                                      double dASoil,
                                      double friction_coeff );

            Vector GetRelativTangentialVelocity( Matrix& T );

            Vector GetRelativVelocity();

            void UpdatePileLocalPoint( );

            Vector NormalVector( Element::Pointer rElement, const GeometryType::CoordinatesArrayType& LocalPoint );

            PointType& GetGlobalCoordinates( const Element& rElement, PointType& rResult, const PointType& LocalCoordinates ) const;

            Matrix TangentialVectors( Element::Pointer rElement,
                                      const GeometryType::CoordinatesArrayType& LocalPoint );

            Matrix TangentialVectorsTotal( Element::Pointer rElement,
                                           const GeometryType::CoordinatesArrayType& LocalPoint );

            Matrix TangentialVectorsGlobal( Element::Pointer rElement,
                                            const GeometryType::CoordinatesArrayType& LocalPoint );

            Matrix TangentialVectors_inOrigin( Element::Pointer rElement,
                                               const GeometryType::CoordinatesArrayType& rPoint );
            //   Vector& GlobalCoordinatesTPileVector(Element::Pointer PileElements, Vector& rResult, PointType const& LocalCoordinates);
    }; // Class Pile_Kinematic_Linear
}  // namespace Kratos.


#endif // KRATOS_STRUCTURAL_APPLICATION_PILE_KINEMATIC_LINEAR_H_INCLUDED defined

