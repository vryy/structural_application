/* *********************************************************
 *
 *   Project Name:        KratosStructuralApplication
 *   Last Modified by:    $Author: hbui $
 *   Date:                $Date: 5 Mar 2020 $
 *
 * ***********************************************************/

#if !defined(KRATOS_VALUES_CONTAINER_CONSTITUTIVE_LAW_3D_H_INCLUDED )
#define  KRATOS_VALUES_CONTAINER_CONSTITUTIVE_LAW_3D_H_INCLUDED

// System includes

// External includes

// Project includes
#include "includes/constitutive_law.h"


namespace Kratos
{

    /**
     * Defines a constitutive law to hold values.
     */

    class ValuesContainerConstitutiveLaw : public ConstitutiveLaw
    {
        public:
            /**
             * Type Definitions
             */
            typedef ConstitutiveLaw BaseType;
            typedef VariableData::KeyType VariableKeyType;
            typedef std::size_t IndexType;
            typedef std::map<VariableKeyType, VariableKeyType> ValuesKeyMapType;

            /**
             * Counted pointer of ValuesContainerConstitutiveLaw
             */
            KRATOS_CLASS_POINTER_DEFINITION(ValuesContainerConstitutiveLaw);

            /**
             * Life Cycle
             */
            /**
             * Default constructor.
             */
            ValuesContainerConstitutiveLaw();

            /**
             * Constructor with other constitutive law.
             */
            ValuesContainerConstitutiveLaw(ConstitutiveLaw::Pointer pOther);

            ConstitutiveLaw::Pointer Clone() const final
            {
                ConstitutiveLaw::Pointer p_new = mpConstitutiveLaw->Clone();
                ConstitutiveLaw::Pointer p_clone( new ValuesContainerConstitutiveLaw(p_new) );
                return p_clone;
            }

            /**
             * Destructor.
             */
            ~ValuesContainerConstitutiveLaw() override;

            /**
             * Operators
             */
            /**
             * Operations
             */
            bool Has( const Variable<int>& rThisVariable ) const final;
            bool Has( const Variable<double>& rThisVariable ) const final;
            bool Has( const Variable<array_1d<double, 3> >& rThisVariable ) const final;
            bool Has( const Variable<Vector>& rThisVariable ) const final;
            bool Has( const Variable<Matrix>& rThisVariable ) const final;

            int& GetValue( const Variable<int>& rThisVariable, int& rValue ) final;
            double& GetValue( const Variable<double>& rThisVariable, double& rValue ) final;
            array_1d<double, 3>& GetValue( const Variable<array_1d<double, 3> >& rThisVariable, array_1d<double, 3>& rValue ) final;
            Vector& GetValue( const Variable<Vector>& rThisVariable, Vector& rValue ) final;
            Matrix& GetValue( const Variable<Matrix>& rThisVariable, Matrix& rValue ) final;

            void SetValue( const Variable<int>& rThisVariable, const int& rValue,
                           const ProcessInfo& rCurrentProcessInfo ) final;
            void SetValue( const Variable<double>& rThisVariable, const double& rValue,
                           const ProcessInfo& rCurrentProcessInfo ) final;
            void SetValue( const Variable<array_1d<double, 3> >& rThisVariable,
                           const array_1d<double, 3> & rValue, const ProcessInfo& rCurrentProcessInfo ) final;
            void SetValue( const Variable<Vector>& rThisVariable, const Vector& rValue,
                           const ProcessInfo& rCurrentProcessInfo ) final;
            void SetValue( const Variable<Matrix>& rThisVariable, const Matrix& rValue,
                           const ProcessInfo& rCurrentProcessInfo ) final;

            /**
             * Material parameters are inizialized
             */
            void InitializeMaterial( const Properties& props,
                                     const GeometryType& geom,
                                     const Vector& ShapeFunctionsValues ) final;

            /**
             * As this constitutive law describes only linear elastic material properties
             * this function is rather useless and in fact does nothing
             */
            void InitializeSolutionStep( const Properties& props,
                                         const GeometryType& geom, //this is just to give the array of nodes
                                         const Vector& ShapeFunctionsValues,
                                         const ProcessInfo& CurrentProcessInfo ) final;

            void InitializeNonLinearIteration( const Properties& props,
                                               const GeometryType& geom, //this is just to give the array of nodes
                                               const Vector& ShapeFunctionsValues,
                                               const ProcessInfo& CurrentProcessInfo ) final;

            void ResetMaterial( const Properties& props,
                                const GeometryType& geom,
                                const Vector& ShapeFunctionsValues ) final;

            void FinalizeNonLinearIteration( const Properties& props,
                                             const GeometryType& geom, //this is just to give the array of nodes
                                             const Vector& ShapeFunctionsValues,
                                             const ProcessInfo& CurrentProcessInfo ) final;

            void FinalizeSolutionStep( const Properties& props,
                                       const GeometryType& geom, //this is just to give the array of nodes
                                       const Vector& ShapeFunctionsValues,
                                       const ProcessInfo& CurrentProcessInfo ) final;

            /**
             * This function is designed to be called once to perform all the checks needed
             * on the input provided. Checks can be "expensive" as the function is designed
             * to catch user's errors.
             * @param props
             * @param geom
             * @param CurrentProcessInfo
             * @return
             */
            int Check( const Properties& props,
                       const GeometryType& geom,
                       const ProcessInfo& CurrentProcessInfo ) const final;

            /**
             * Computes the material response in terms of Cauchy stresses and constitutive tensor
             * @see Parameters
             */
            void CalculateMaterialResponseCauchy (typename BaseType::Parameters& rValues) final;

            /**
             * returns the size of the strain vector of the current constitutive law
             * NOTE: this function HAS TO BE IMPLEMENTED by any derived class
             */
            SizeType GetStrainSize() const final
            {
                return mpConstitutiveLaw->GetStrainSize();
            }

            void GetLawFeatures(typename BaseType::Features& rFeatures) const final
            {
                rFeatures.SetStrainMeasure(mpConstitutiveLaw->GetStrainMeasure());
            }

            /**
             * Input and output
             */
            /**
             * Turn back information as a string.
             */
            std::string Info() const final
            {
                return mpConstitutiveLaw->Info();
            }

            /**
             * Print information about this object.
             */
            void PrintInfo(std::ostream& rOStream) const final
            {
                mpConstitutiveLaw->PrintInfo(rOStream);
            }

            /**
             * Print object's data.
             */
            void PrintData(std::ostream& rOStream) const final
            {
                mpConstitutiveLaw->PrintData(rOStream);
            }

        private:

            ///@name Serialization
            ///@{

            friend class Serializer;

            void save( Serializer& rSerializer ) const final
            {
                KRATOS_SERIALIZE_SAVE_BASE_CLASS( rSerializer, ConstitutiveLaw );
                rSerializer.save( "ConstitutiveLaw", mpConstitutiveLaw );
            }

            void load( Serializer& rSerializer ) final
            {
                KRATOS_SERIALIZE_LOAD_BASE_CLASS( rSerializer, ConstitutiveLaw );
                rSerializer.load( "ConstitutiveLaw", mpConstitutiveLaw );
            }

            ///@}

            /**
             * Private member variables
             */

            ConstitutiveLaw::Pointer mpConstitutiveLaw;

            std::vector<int> mIntValues;
            std::vector<double> mDoubleValues;
            std::vector<array_1d<double, 3> > mArray1DValues;
            std::vector<Vector> mVectorValues;
            std::vector<Matrix> mMatrixValues;

            ValuesKeyMapType mValuesPosition;

            /**
             * Un accessible methods
             */
    }; // Class ValuesContainerConstitutiveLaw

} // namespace Kratos.

#endif // KRATOS_VALUES_CONTAINER_CONSTITUTIVE_LAW_3D_H_INCLUDED  defined
