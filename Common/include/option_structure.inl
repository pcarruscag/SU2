/*!
 * \file option_structure.inl
 * \brief Template derived classes from COption, defined here as we
 *        only include them where needed to reduce compilation time.
 * \author J. Hicken, B. Tracey
 * \version 8.5.0 "Harrier"
 *
 * SU2 Project Website: https://su2code.github.io
 *
 * The SU2 Project is maintained by the SU2 Foundation
 * (http://su2foundation.org)
 *
 * Copyright 2012-2026, SU2 Contributors (cf. AUTHORS.md)
 *
 * SU2 is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public
 * License as published by the Free Software Foundation; either
 * version 2.1 of the License, or (at your option) any later version.
 *
 * SU2 is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with SU2. If not, see <http://www.gnu.org/licenses/>.
 */

#include "option_structure.hpp"
#include "parallelization/mpi_structure.hpp"
using namespace std;

template <class Tenum, class TField>
class COptionEnum final : public COptionBase {
  const map<string, Tenum>& m;
  TField& field;      // Reference to the fieldname
  const Tenum def;    // Default value
  const string name;  // identifier for the option

 public:
  COptionEnum() = delete;

  COptionEnum(string optionFieldName, const map<string, Tenum>& valM, TField& optionField, Tenum defaultValue)
      : m(valM), field(optionField), def(defaultValue), name(std::move(optionFieldName)) {}

  string SetValue(const vector<string>& optionValue) override {
    COptionBase::SetValue(optionValue);
    // Check if there is more than one string
    string out = OptionCheckMultipleValues(optionValue, "enum", name);
    if (out.compare("") != 0) {
      return out;
    }

    // Check to see if the enum value is in the map
    auto it = m.find(optionValue[0]);

    if (it == m.cend()) {
      stringstream ss;
      ss << name << ": invalid option value " << optionValue[0] << ".\nDid you mean";
      for (auto& item : m) ss << ", " << item.first;
      ss << "?";
      return ss.str();
    }
    // If it is there, set the option value
    field = it->second;
    return "";
  }

  void SetDefault() override { field = def; }
};

template <typename Scalar>
class COptionScalar : public COptionBase {
 protected:
  Scalar& field;          // Reference to the fieldname
  const Scalar def;       // Default value
  const string name;      // identifier for the option
  const string typeName;  // name for the scalar type

 public:
  COptionScalar() = delete;

  COptionScalar(const string& valTypeName, const string& optionFieldName, Scalar& optionField, Scalar defaultValue)
      : field(optionField), def(defaultValue), name(optionFieldName), typeName(valTypeName) {}

  string SetValue(const vector<string>& optionValue) override {
    COptionBase::SetValue(optionValue);

    string out = OptionCheckMultipleValues(optionValue, typeName, name);
    if (!out.empty()) return out;

    istringstream is(optionValue.front());
    if (is >> field) return "";

    return BadValue(typeName, name);
  }

  void SetDefault() final { field = def; }
};

class COptionDouble final : public COptionScalar<su2double> {
 public:
  template <class... Ts>
  COptionDouble(Ts&&... args) : COptionScalar<su2double>("su2double", args...) {}
};

class COptionInt final : public COptionScalar<int> {
 public:
  template <class... Ts>
  COptionInt(Ts&&... args) : COptionScalar<int>("int", args...) {}
};

class COptionULong final : public COptionScalar<unsigned long> {
 public:
  template <class... Ts>
  COptionULong(Ts&&... args) : COptionScalar<unsigned long>("unsigned long", args...) {}
};

class COptionUShort final : public COptionScalar<unsigned short> {
 public:
  template <class... Ts>
  COptionUShort(Ts&&... args) : COptionScalar<unsigned short>("unsigned short", args...) {}
};

class COptionLong final : public COptionScalar<long> {
 public:
  template <class... Ts>
  COptionLong(Ts&&... args) : COptionScalar<long>("long", args...) {}
};

class COptionBool final : public COptionScalar<bool> {
 public:
  template <class... Ts>
  COptionBool(Ts&&... args) : COptionScalar<bool>("bool", args...) {}

  string SetValue(const vector<string>& optionValue) override {
    COptionBase::SetValue(optionValue);

    string result;
    auto msg = COptionScalar<string>("bool", name, result, "").SetValue(optionValue);

    if (!msg.empty()) return msg;

    if (result.compare("YES") == 0) {
      field = true;
      return "";
    }
    if (result.compare("NO") == 0) {
      field = false;
      return "";
    }

    return BadValue("bool", name);
  }
};

class COptionString final : public COptionBase {
 protected:
  string& field;      // Reference to the fieldname
  const string def;   // Default value
  const string name;  // identifier for the option

 public:
  COptionString() = delete;

  COptionString(const string& optionFieldName, string& optionField, string defaultValue)
      : field(optionField), def(defaultValue), name(optionFieldName) {}

  string SetValue(const vector<string>& optionValue) override {
    COptionBase::SetValue(optionValue);

    string out = OptionCheckMultipleValues(optionValue, "string", name);
    if (!out.empty()) return out;

    field = optionValue.front();
    return "";
  }

  void SetDefault() override { field = def; }
};

template <class Tenum, class TField>
class COptionEnumList final : public COptionBase {
  const map<string, Tenum>& m;
  TField*& field;
  unsigned short& mySize;
  const string name;

 public:
  COptionEnumList() = delete;

  COptionEnumList(string optionFieldName, const map<string, Tenum>& valM, TField*& optionField,
                  unsigned short& listSize)
      : m(valM), field(optionField), mySize(listSize), name(optionFieldName) {
    field = nullptr;
  }

  ~COptionEnumList() override {
    delete[] field;
    field = nullptr;
  }

  string SetValue(const vector<string>& optionValue) override {
    COptionBase::SetValue(optionValue);
    if (optionValue.size() == 1 && optionValue[0].compare("NONE") == 0) {
      mySize = 0;
      return "";
    }
    // size is the length of the option list
    mySize = optionValue.size();
    field = new TField[mySize];

    for (unsigned short i = 0; i < mySize; i++) {
      // Check to see if the enum value is in the map

      auto it = m.find(optionValue[i]);

      if (it == m.cend()) {
        stringstream ss;
        ss << name << ": invalid option value " << optionValue[i] << ".\nDid you mean";
        for (auto& item : m) ss << ", " << item.first;
        ss << "?";
        return ss.str();
      }
      // If it is there, set the option value
      field[i] = it->second;
    }
    return "";
  }

  void SetDefault() override { mySize = 0; }
};

template <class Type>
class COptionArray final : public COptionBase {
  string name;            // Identifier for the option
  const int size;         // Number of elements
  const bool allowFewer;  // Allow smaller size
  Type* field;            // Reference to the field

 public:
  COptionArray(string optionFieldName, const int listSize, const bool valAllowFewer, Type* optionField)
      : name(std::move(optionFieldName)), size(listSize), allowFewer(valAllowFewer), field(optionField) {}

  string SetValue(const vector<string>& optionValue) override {
    COptionBase::SetValue(optionValue);
    // Check that the size is correct
    if ((optionValue.size() < size_t(size) && !allowFewer) || optionValue.size() > size_t(size)) {
      string newstring;
      newstring.append(this->name);
      newstring.append(": wrong number of arguments: ");
      stringstream ss;
      ss << this->size;
      newstring.append(ss.str());
      newstring.append(" expected, ");
      stringstream ss2;
      ss2 << optionValue.size();
      newstring.append(ss2.str());
      newstring.append(" found");
      return newstring;
    }
    for (size_t i = 0; i < optionValue.size(); i++) {
      istringstream is(optionValue[i]);
      if (!(is >> field[i])) {
        return BadValue(" array", this->name);
      }
    }
    return "";
  }

  void SetDefault() override {}
};

template <typename Scalar>
class COptionScalarList : public COptionBase {
  Scalar*& field;          // reference to the field
  const string name;       // identifier for the option
  unsigned short& mySize;  // size of the list
  const string typeName;   // name of the scalar type

 public:
  COptionScalarList() = delete;

  COptionScalarList(const string& valTypeName, const string& optionFieldName, unsigned short& listSize,
                    Scalar*& optionField)
      : field(optionField), name(optionFieldName), mySize(listSize), typeName(valTypeName) {
    field = nullptr;
  }

  ~COptionScalarList() override {
    delete[] field;
    // prevent double free
    field = nullptr;
  }

  string SetValue(const vector<string>& optionValue) final {
    COptionBase::SetValue(optionValue);
    // The size is the length of optionValue
    mySize = optionValue.size();
    if (mySize == 1 && optionValue[0].compare("NONE") == 0) {
      // No options
      mySize = 0;
      return "";
    }

    // Parse all of the options
    field = new Scalar[mySize];
    for (unsigned short i = 0; i < mySize; i++) {
      istringstream is(optionValue[i]);
      Scalar val;
      if (!(is >> val)) {
        return BadValue(typeName + " list", name);
      }
      field[i] = std::move(val);
    }
    return "";
  }

  void SetDefault() final {
    mySize = 0;  // There is no default value for list
  }
};

class COptionDoubleList final : public COptionScalarList<su2double> {
 public:
  template <class... Ts>
  COptionDoubleList(Ts&&... args) : COptionScalarList<su2double>("su2double", args...) {}
};

class COptionShortList final : public COptionScalarList<short> {
 public:
  template <class... Ts>
  COptionShortList(Ts&&... args) : COptionScalarList<short>("short", args...) {}
};

class COptionUShortList final : public COptionScalarList<unsigned short> {
 public:
  template <class... Ts>
  COptionUShortList(Ts&&... args) : COptionScalarList<unsigned short>("unsigned short", args...) {}
};

class COptionULongList final : public COptionScalarList<unsigned long> {
 public:
  template <class... Ts>
  COptionULongList(Ts&&... args) : COptionScalarList<unsigned long>("unsigned long", args...) {}
};

class COptionStringList final : public COptionScalarList<string> {
 public:
  template <class... Ts>
  COptionStringList(Ts&&... args) : COptionScalarList<string>("string", args...) {}
};

class COptionConvect : public COptionBase {
  string name;  // identifier for the option
  unsigned short& space;
  CENTERED& centered;
  UPWIND& upwind;

 public:
  COptionConvect(string optionFieldName, unsigned short& spaceField, CENTERED& centeredField, UPWIND& upwindField)
      : name(optionFieldName), space(spaceField), centered(centeredField), upwind(upwindField) {}

  string SetValue(const vector<string>& optionValue) override {
    COptionBase::SetValue(optionValue);

    string out = OptionCheckMultipleValues(optionValue, "unsigned short", this->name);
    if (out.compare("") != 0) {
      return out;
    }

    if (CENTERED_MAP.count(optionValue[0])) {
      this->space = SPACE_CENTERED;
      this->centered = CENTERED_MAP.find(optionValue[0])->second;
      this->upwind = UPWIND::NONE;
      return "";
    }
    if (UPWIND_MAP.count(optionValue[0])) {
      this->space = SPACE_UPWIND;
      this->upwind = UPWIND_MAP.find(optionValue[0])->second;
      this->centered = CENTERED::NONE;
      return "";
    }
    // Make them defined in case something weird happens
    SetDefault();
    return BadValue("convect", this->name);
  }

  void SetDefault() override {
    this->centered = CENTERED::NONE;
    this->upwind = UPWIND::NONE;
    this->space = NO_CONVECTIVE;
  }
};

class COptionFEMConvect : public COptionBase {
  string name;  // identifier for the option
  unsigned short& space;
  unsigned short& fem;

 public:
  COptionFEMConvect(string optionFieldName, unsigned short& spaceField, unsigned short& femField)
      : space(spaceField), fem(femField) {
    this->name = optionFieldName;
  }

  ~COptionFEMConvect() override{};
  string SetValue(const vector<string>& optionValue) override {
    COptionBase::SetValue(optionValue);

    string out = OptionCheckMultipleValues(optionValue, "unsigned short", this->name);
    if (out.compare("") != 0) {
      return out;
    }

    if (FEM_MAP.count(optionValue[0])) {
      this->space = FINITE_ELEMENT;
      this->fem = FEM_MAP.find(optionValue[0])->second;
      return "";
    }

    // Make them defined in case something weird happens
    this->fem = NO_FEM;
    return BadValue("convect", this->name);
  }

  void SetDefault() override { this->fem = NO_FEM; }
};

class COptionMathProblem : public COptionBase {
  string name;  // identifier for the option
  bool& contAdjoint;
  bool contAdjointDef;
  bool& discAdjoint;
  bool discAdjointDef;
  bool& restart;
  bool restartDef;

 public:
  COptionMathProblem(string optionFieldName, bool& contAdjointField, bool contAdjointDefault, bool& discAdjointField,
                     bool discAdjointDefault, bool& restartField, bool restartDefault)
      : contAdjoint(contAdjointField), discAdjoint(discAdjointField), restart(restartField) {
    name = optionFieldName;
    contAdjointDef = contAdjointDefault;
    discAdjointDef = discAdjointDefault;
    restartDef = restartDefault;
  }

  ~COptionMathProblem() override{};
  string SetValue(const vector<string>& optionValue) override {
    COptionBase::SetValue(optionValue);
    string out = OptionCheckMultipleValues(optionValue, "unsigned short", name);
    if (out.compare("") != 0) {
      return out;
    } else if (optionValue[0] == "ADJOINT") {
      return BadValue("math problem (try CONTINUOUS_ADJOINT)", name);
    } else if (optionValue[0] == "DIRECT") {
      contAdjoint = false;
      discAdjoint = false;
      restart = false;
      return "";
    } else if (optionValue[0] == "CONTINUOUS_ADJOINT") {
      contAdjoint = true;
      discAdjoint = false;
      restart = true;
      return "";
    } else if (optionValue[0] == "DISCRETE_ADJOINT") {
      discAdjoint = true;
      contAdjoint = false;
      restart = true;
      return "";
    }
    return BadValue("math problem", name);
  }

  void SetDefault() override {
    contAdjoint = contAdjointDef;
    discAdjoint = discAdjointDef;
    restart = restartDef;
  }
};

class COptionDVParam : public COptionBase {
  string name;  // identifier for the option
  unsigned short& nDV;
  su2double**& paramDV;
  string*& ffdTag;
  unsigned short*& designVariable;

 public:
  COptionDVParam(string optionFieldName, unsigned short& nDVField, su2double**& paramDVField, string*& ffdTagField,
                 unsigned short*& designVariableField)
      : nDV(nDVField), paramDV(paramDVField), ffdTag(ffdTagField), designVariable(designVariableField) {
    this->name = optionFieldName;
  }

  ~COptionDVParam() override{};

  string SetValue(const vector<string>& optionValue) override {
    COptionBase::SetValue(optionValue);
    if ((optionValue.size() == 1) && (optionValue[0].compare("NONE") == 0)) {
      this->nDV = 0;
      return "";
    }

    // Cannot have ; at the beginning or the end
    if (optionValue[0].compare(";") == 0) {
      string newstring;
      newstring.append(this->name);
      newstring.append(": may not have beginning semicolon");
      return newstring;
    }
    if (optionValue[optionValue.size() - 1].compare(";") == 0) {
      string newstring;
      newstring.append(this->name);
      newstring.append(": may not have ending semicolon");
      return newstring;
    }

    // use the ";" token to determine the number of design variables
    // This works because semicolon is not one of the delimiters in tokenize string
    this->nDV = 0;
    // unsigned int num_semi = 0;
    for (unsigned int i = 0; i < static_cast<unsigned int>(optionValue.size()); i++) {
      if (optionValue[i].compare(";") == 0) {
        this->nDV++;
        //        num_semi++;
      }
    }

    // One more design variable than semicolon
    this->nDV++;

    if ((this->nDV > 0) && (this->designVariable == nullptr)) {
      string newstring;
      newstring.append(this->name);
      newstring.append(
          ": Design_Variable array has not been allocated. Check that DV_KIND appears before DV_PARAM in configuration "
          "file.");
      return newstring;
    }

    this->paramDV = new su2double*[this->nDV];
    for (unsigned short iDV = 0; iDV < this->nDV; iDV++) {
      this->paramDV[iDV] = new su2double[MAX_PARAMETERS];
    }

    this->ffdTag = new string[this->nDV];

    vector<unsigned short> nParamDV(nDV, 0);
    unsigned short totalnParamDV = 0;
    stringstream ss;
    unsigned int i = 0;

    for (unsigned short iDV = 0; iDV < this->nDV; iDV++) {
      switch (this->designVariable[iDV]) {
        case NO_DEFORMATION:
          nParamDV[iDV] = 0;
          break;
        case FFD_SETTING:
          nParamDV[iDV] = 0;
          break;
        case FFD_CONTROL_POINT_2D:
          nParamDV[iDV] = 5;
          break;
        case FFD_CAMBER_2D:
          nParamDV[iDV] = 2;
          break;
        case FFD_THICKNESS_2D:
          nParamDV[iDV] = 2;
          break;
        case HICKS_HENNE:
          nParamDV[iDV] = 2;
          break;
        case HICKS_HENNE_CAMBER:
          nParamDV[iDV] = 1;
          break;
        case SURFACE_BUMP:
          nParamDV[iDV] = 3;
          break;
        case CST:
          nParamDV[iDV] = 3;
          break;
        case ANGLE_OF_ATTACK:
          nParamDV[iDV] = 1;
          break;
        case SCALE:
          nParamDV[iDV] = 0;
          break;
        case TRANSLATION:
          nParamDV[iDV] = 3;
          break;
        case ROTATION:
          nParamDV[iDV] = 6;
          break;
        case NACA_4DIGITS:
          nParamDV[iDV] = 3;
          break;
        case PARABOLIC:
          nParamDV[iDV] = 2;
          break;
        case AIRFOIL:
          nParamDV[iDV] = 2;
          break;
        case FFD_CONTROL_POINT:
          nParamDV[iDV] = 7;
          break;
        case FFD_NACELLE:
          nParamDV[iDV] = 6;
          break;
        case FFD_GULL:
          nParamDV[iDV] = 2;
          break;
        case FFD_TWIST:
          nParamDV[iDV] = 8;
          break;
        case FFD_ROTATION:
          nParamDV[iDV] = 7;
          break;
        case FFD_CONTROL_SURFACE:
          nParamDV[iDV] = 7;
          break;
        case FFD_CAMBER:
          nParamDV[iDV] = 3;
          break;
        case FFD_THICKNESS:
          nParamDV[iDV] = 3;
          break;
        case FFD_ANGLE_OF_ATTACK:
          nParamDV[iDV] = 2;
          break;
        case SURFACE_FILE:
          nParamDV[iDV] = 0;
          break;
        case DV_EFIELD:
          nParamDV[iDV] = 2;
          break;
        case DV_YOUNG:
          nParamDV[iDV] = 0;
          break;
        case DV_POISSON:
          nParamDV[iDV] = 0;
          break;
        case DV_RHO:
          nParamDV[iDV] = 0;
          break;
        case DV_RHO_DL:
          nParamDV[iDV] = 0;
          break;
        case SCALE_GRID:
          nParamDV[iDV] = 0;
          break;
        case TRANSLATE_GRID:
          nParamDV[iDV] = 3;
          break;
        case ROTATE_GRID:
          nParamDV[iDV] = 6;
          break;
        default: {
          string newstring;
          newstring.append(this->name);
          newstring.append(": undefined design variable type found in configuration file. ");
          return newstring;
        }
      }
      totalnParamDV += nParamDV[iDV];
    }

    if (totalnParamDV > optionValue.size()) {
      SU2_MPI::Error("Wrong number of arguments for DV_PARAM!", CURRENT_FUNCTION);
    }

    for (unsigned short iDV = 0; iDV < this->nDV; iDV++) {
      for (unsigned short iParamDV = 0; iParamDV < nParamDV[iDV]; iParamDV++) {
        ss << optionValue[i] << " ";

        if ((iParamDV == 0) &&
            ((this->designVariable[iDV] == NO_DEFORMATION) || (this->designVariable[iDV] == FFD_SETTING) ||
             (this->designVariable[iDV] == FFD_ANGLE_OF_ATTACK) ||
             (this->designVariable[iDV] == FFD_CONTROL_POINT_2D) || (this->designVariable[iDV] == FFD_CAMBER_2D) ||
             (this->designVariable[iDV] == FFD_THICKNESS_2D) || (this->designVariable[iDV] == FFD_CONTROL_POINT) ||
             (this->designVariable[iDV] == FFD_NACELLE) || (this->designVariable[iDV] == FFD_GULL) ||
             (this->designVariable[iDV] == FFD_TWIST) || (this->designVariable[iDV] == FFD_ROTATION) ||
             (this->designVariable[iDV] == FFD_CONTROL_SURFACE) || (this->designVariable[iDV] == FFD_CAMBER) ||
             (this->designVariable[iDV] == FFD_THICKNESS))) {
          ss >> this->ffdTag[iDV];
          this->paramDV[iDV][iParamDV] = 0;
        } else
          ss >> this->paramDV[iDV][iParamDV];

        i++;
      }
      if (iDV < (this->nDV - 1)) {
        if (optionValue[i].compare(";") != 0) {
          string newstring;
          newstring.append(this->name);
          newstring.append(": a design variable in the configuration file has the wrong number of parameters");
          return newstring;
        }
        i++;
      }
    }

    // Need to return something...
    return "";
  }

  void SetDefault() override {
    this->nDV = 0;
    this->paramDV = nullptr;
    this->ffdTag = nullptr;
    // Don't mess with the Design_Variable because it's an input, not modified
  }
};

class COptionDVValue : public COptionBase {
  string name;  // identifier for the option
  unsigned short*& nDVValue;
  su2double**& valueDV;
  unsigned short& nDV;
  su2double**& paramDV;
  unsigned short*& designVariable;

 public:
  COptionDVValue(string optionFieldName, unsigned short*& nDVValueField, su2double**& valueDVField,
                 unsigned short& nDVField, su2double**& paramDVField, unsigned short*& designVariableField)
      : nDVValue(nDVValueField),
        valueDV(valueDVField),
        nDV(nDVField),
        paramDV(paramDVField),
        designVariable(designVariableField) {
    this->name = optionFieldName;
  }

  ~COptionDVValue() override{};

  string SetValue(const vector<string>& optionValue) override {
    COptionBase::SetValue(optionValue);
    if ((optionValue.size() == 1) && (optionValue[0].compare("NONE") == 0)) {
      this->nDVValue = nullptr;
      return "";
    }

    if ((this->nDV > 0) && (this->designVariable == nullptr)) {
      string newstring;
      newstring.append(this->name);
      newstring.append(
          ": Design_Variable array has not been allocated. Check that DV_KIND appears before DV_VALUE in configuration "
          "file.");
      return newstring;
    }
    if ((this->nDV > 0) && (this->paramDV == nullptr)) {
      string newstring;
      newstring.append(this->name);
      newstring.append(
          ": Design_Parameter array has not been allocated. Check that DV_PARAM appears before DV_VALUE in "
          "configuration file.");
      return newstring;
    }

    this->valueDV = new su2double*[this->nDV];
    this->nDVValue = new unsigned short[this->nDV];

    for (unsigned short iDV = 0; iDV < this->nDV; iDV++) {
      this->valueDV[iDV] = new su2double[3];
    }

    unsigned short nValueDV = 0;
    unsigned short totalnValueDV = 0;
    stringstream ss;
    unsigned int i = 0;
    for (unsigned short iDV = 0; iDV < this->nDV; iDV++) {
      switch (this->designVariable[iDV]) {
        case FFD_CONTROL_POINT:
          if ((this->paramDV[iDV][4] == 0) && (this->paramDV[iDV][5] == 0) && (this->paramDV[iDV][6] == 0)) {
            nValueDV = 3;
          } else {
            nValueDV = 1;
          }
          break;
        case FFD_CONTROL_POINT_2D:
          if ((this->paramDV[iDV][3] == 0) && (this->paramDV[iDV][4] == 0)) {
            nValueDV = 2;
          } else {
            nValueDV = 1;
          }
          break;
        default:
          nValueDV = 1;
      }

      this->nDVValue[iDV] = nValueDV;

      totalnValueDV += nValueDV;

      for (unsigned short iValueDV = 0; iValueDV < nValueDV; iValueDV++) {
        if (i >= optionValue.size()) {
          string newstring;
          newstring.append(this->name);
          newstring.append(": DV_VALUE does not contain enough entries to match DV_KIND or DV_PARAM.");
          return newstring;
        }

        ss << optionValue[i] << " ";

        ss >> this->valueDV[iDV][iValueDV];

        i++;
      }
    }

    if (i != totalnValueDV) {
      string newstring;
      newstring.append(this->name);
      newstring.append(": a design variable in the configuration file has the wrong number of values");
      return newstring;
    }

    // Need to return something...
    return "";
  }

  void SetDefault() override {
    this->nDVValue = nullptr;
    this->valueDV = nullptr;
    // Don't mess with the Design_Variable because it's an input, not modified
  }
};

class COptionFFDDef : public COptionBase {
  string name;
  unsigned short& nFFD;
  su2double**& coordFFD;
  string*& ffdTag;

 public:
  COptionFFDDef(string optionFieldName, unsigned short& nFFDField, su2double**& coordFFDField, string*& ffdTagField)
      : name(optionFieldName), nFFD(nFFDField), coordFFD(coordFFDField), ffdTag(ffdTagField) {
    nFFD = 0;
    coordFFD = nullptr;
    ffdTag = nullptr;
  }

  ~COptionFFDDef() override {
    for (unsigned short i = 0; i < nFFD; ++i) {
      delete[] coordFFD[i];
    }
    delete[] coordFFD;
    coordFFD = nullptr;
    delete[] ffdTag;
    ffdTag = nullptr;
  };

  string SetValue(const vector<string>& optionValue) override {
    COptionBase::SetValue(optionValue);
    if ((optionValue.size() == 1) && (optionValue[0].compare("NONE") == 0)) {
      return "";
    }
    // Cannot have ; at the beginning or the end
    if (optionValue[0].compare(";") == 0) {
      return name + ": may not have beginning semicolon";
    }
    if (optionValue[optionValue.size() - 1].compare(";") == 0) {
      return name + ": may not have ending semicolon";
    }

    // use the ";" token to determine the number of design variables
    // This works because semicolon is not one of the delimiters in tokenize string
    this->nFFD = 0;
    for (unsigned int i = 0; i < static_cast<unsigned int>(optionValue.size()); i++) {
      if (optionValue[i].compare(";") == 0) {
        this->nFFD++;
      }
    }

    // One more design variable than semicolon
    this->nFFD++;

    this->coordFFD = new su2double*[this->nFFD];
    for (unsigned short iFFD = 0; iFFD < this->nFFD; iFFD++) {
      this->coordFFD[iFFD] = new su2double[25];
    }

    this->ffdTag = new string[this->nFFD];

    unsigned short nCoordFFD = 0;
    stringstream ss;
    unsigned int i = 0;

    for (unsigned short iFFD = 0; iFFD < this->nFFD; iFFD++) {
      nCoordFFD = 25;

      for (unsigned short iCoordFFD = 0; iCoordFFD < nCoordFFD; iCoordFFD++) {
        ss << optionValue[i] << " ";

        if (iCoordFFD == 0)
          ss >> this->ffdTag[iFFD];
        else
          ss >> this->coordFFD[iFFD][iCoordFFD - 1];

        i++;
      }

      if (iFFD < (this->nFFD - 1)) {
        if (optionValue[i].compare(";") != 0) {
          string newstring;
          newstring.append(this->name);
          newstring.append(": a FFD box in the configuration file has the wrong number of parameters");
          return newstring;
        }
        i++;
      }
    }

    // Need to return something...
    return "";
  }

  void SetDefault() override {}
};

class COptionFFDDegree : public COptionBase {
  string name;
  unsigned short& nFFD;
  unsigned short**& degreeFFD;

 public:
  COptionFFDDegree(string optionFieldName, unsigned short& nFFDField, unsigned short**& degreeFFDField)
      : name(optionFieldName), nFFD(nFFDField), degreeFFD(degreeFFDField) {
    nFFD = 0;
    degreeFFD = nullptr;
  }

  ~COptionFFDDegree() override {
    for (unsigned short i = 0; i < nFFD; ++i) {
      delete[] degreeFFD[i];
    }
    delete[] degreeFFD;
    degreeFFD = nullptr;
  };

  string SetValue(const vector<string>& optionValue) override {
    COptionBase::SetValue(optionValue);
    if ((optionValue.size() == 1) && (optionValue[0].compare("NONE") == 0)) {
      return "";
    }
    // Cannot have ; at the beginning or the end
    if (optionValue[0].compare(";") == 0) {
      return name + ": may not have beginning semicolon";
    }
    if (optionValue[optionValue.size() - 1].compare(";") == 0) {
      return name + ": may not have ending semicolon";
    }

    // use the ";" token to determine the number of design variables
    // This works because semicolon is not one of the delimiters in tokenize string
    this->nFFD = 0;
    for (unsigned int i = 0; i < static_cast<unsigned int>(optionValue.size()); i++) {
      if (optionValue[i].compare(";") == 0) {
        this->nFFD++;
      }
    }

    // One more design variable than semicolon
    this->nFFD++;

    this->degreeFFD = new unsigned short*[this->nFFD];
    for (unsigned short iFFD = 0; iFFD < this->nFFD; iFFD++) {
      this->degreeFFD[iFFD] = new unsigned short[3];
    }

    unsigned short nDegreeFFD = 0;
    stringstream ss;
    unsigned int i = 0;

    for (unsigned short iFFD = 0; iFFD < this->nFFD; iFFD++) {
      nDegreeFFD = 3;

      for (unsigned short iDegreeFFD = 0; iDegreeFFD < nDegreeFFD; iDegreeFFD++) {
        ss << optionValue[i] << " ";
        ss >> this->degreeFFD[iFFD][iDegreeFFD];
        i++;
      }

      if (iFFD < (this->nFFD - 1)) {
        if (optionValue[i].compare(";") != 0) {
          string newstring;
          newstring.append(this->name);
          newstring.append(": a FFD degree in the configuration file has the wrong number of parameters");
          return newstring;
        }
        i++;
      }
    }

    // Need to return something...
    return "";
  }

  void SetDefault() override {}
};

class COptionInlet : public COptionBase {
  string name;  // identifier for the option
  unsigned short& size;
  string*& marker;
  su2double*& ttotal;
  su2double*& ptotal;
  su2double**& flowdir;

 public:
  COptionInlet(string optionFieldName, unsigned short& nMarkerInlet, string*& markerInlet, su2double*& valTtotal,
               su2double*& valPtotal, su2double**& flowDir)
      : name(optionFieldName),
        size(nMarkerInlet),
        marker(markerInlet),
        ttotal(valTtotal),
        ptotal(valPtotal),
        flowdir(flowDir) {
    size = 0;
    marker = nullptr;
    ttotal = nullptr;
    ptotal = nullptr;
    flowdir = nullptr;
  }

  ~COptionInlet() override {
    delete[] marker;
    delete[] ttotal;
    delete[] ptotal;
    for (unsigned short i = 0; i < size; ++i) {
      delete[] flowdir[i];
    }
    delete[] flowdir;
    marker = nullptr;
    ttotal = nullptr;
    ptotal = nullptr;
    flowdir = nullptr;
  }

  string SetValue(const vector<string>& optionValue) override {
    COptionBase::SetValue(optionValue);
    const unsigned short totalVals = optionValue.size();
    if ((totalVals == 1) && (optionValue[0].compare("NONE") == 0)) {
      return "";
    }
    if (totalVals % 6 != 0) {
      return name + ": must have a number of entries divisible by 6";
    }

    const unsigned short nVals = totalVals / 6;
    size = nVals;
    marker = new string[nVals];
    ttotal = new su2double[nVals];
    ptotal = new su2double[nVals];
    flowdir = new su2double*[nVals];
    for (unsigned long i = 0; i < nVals; i++) {
      flowdir[i] = new su2double[3];
    }

    bool err = false;

    auto getval = [&](unsigned short i, unsigned short j) {
      istringstream ss(optionValue[6 * i + j]);
      su2double val;
      if (!(ss >> val)) err = true;
      return val;
    };

    for (unsigned short i = 0; i < nVals; i++) {
      marker[i].assign(optionValue[6 * i]);
      ttotal[i] = getval(i, 1);
      ptotal[i] = getval(i, 2);
      flowdir[i][0] = getval(i, 3);
      flowdir[i][1] = getval(i, 4);
      flowdir[i][2] = getval(i, 5);

      if (err) return BadValue("inlet", name);
    }
    return "";
  }

  void SetDefault() override {}
};

// Base helper for when T is not an array, does dummy allocation and de-allocation.
template <class T>
struct CStringValuesListHelper {
  static T resize(unsigned short) { return T(); }
  static T& Access(T& val, unsigned short) { return val; }
  static void clear(T&) {}
};

// Specialization for pointer types (multiple values per string).
template <class T>
struct CStringValuesListHelper<T*> {
  static T* resize(unsigned short n) { return new T[n]; }
  static T& Access(T* ptr, unsigned short i) { return ptr[i]; }
  static void clear(T* ptr) { delete[] ptr; }
};

// Class where the option is represented by (string, N * "some type", string, N * "some type", ...)
/*!
 * \brief Whether a config token is a numeric value rather than a name.
 *
 * Options that interleave marker names with numbers have to tell the two apart. Testing the first
 * character for a letter is not enough: mesh formats such as CGNS routinely produce boundary names
 * that begin with a digit (4000_QUAD_4_Bdy6), which such a test reads as a value. Requiring the
 * whole token to parse as a number is unambiguous for every name that is not purely numeric.
 */
inline bool IsNumericToken(const std::string& token) {
  if (token.empty()) return false;
  char* end = nullptr;
  std::strtod(token.c_str(), &end);
  return (end != token.c_str()) && (*end == '\0');
}

template <class Type>
class COptionStringValuesList final : public COptionBase {
  const string name;                   // identifier for the option
  unsigned short& size;                // number of string-value pairs
  string*& strings;                    // the strings in the option
  Type*& values;                       // the values per string
  unsigned short& numVals;             // how many values per string
  unsigned short optionalNumVals = 0;  // num_vals points to this when it is not provided in the ctor.

 public:
  COptionStringValuesList(string valName, unsigned short& valSize, string*& valStrings, Type*& valValues,
                          unsigned short& valNumVals)
      : name(valName), size(valSize), strings(valStrings), values(valValues), numVals(valNumVals) {
    strings = nullptr;
    values = nullptr;
  }

  COptionStringValuesList(string valName, unsigned short& valSize, string*& valStrings, Type*& valValues)
      : name(valName), size(valSize), strings(valStrings), values(valValues), numVals(optionalNumVals) {
    strings = nullptr;
    values = nullptr;
  }

  ~COptionStringValuesList() override {
    delete[] strings;
    strings = nullptr;
    for (unsigned short i = 0; i < size; ++i) {
      CStringValuesListHelper<Type>::clear(values[i]);
    }
    delete[] values;
    values = nullptr;
  }

  string SetValue(const vector<string>& optionValue) override {
    COptionBase::SetValue(optionValue);
    unsigned short optionSize = optionValue.size();
    if ((optionSize == 1) && (optionValue[0].compare("NONE") == 0)) {
      size = 0;
      numVals = 0;
      return "";
    }

    /*--- Determine the number of strings: a field that does not parse as a number starts a new string,
     * anything that does is one of its values. Testing only the first character for a letter would
     * misread the digit-leading marker names that CGNS meshes produce. Additionally, determine the
     * number of values that are prescribed per string. ---*/
    vector<unsigned short> numValsPerString;
    /*--- Loop through the fields of the option. ---*/
    for (const auto& val : optionValue) {
      if (!IsNumericToken(val)) {
        numValsPerString.push_back(0);
      } else {
        if (numValsPerString.empty())
          SU2_MPI::Error(name + string(" must begin with a marker name, but starts with the value \"") + val +
                             string("\". A marker whose name is purely numeric cannot be told apart from a value."),
                         CURRENT_FUNCTION);
        numValsPerString.back()++;
      }
    }

    /*--- Check that the same amount of values are defined per string. ---*/
    for (auto n : numValsPerString) {
      if (numValsPerString[0] != n)
        SU2_MPI::Error(string("Unequal number of values defined for ") + name, CURRENT_FUNCTION);
    }
    numVals = numValsPerString[0];
    size = numValsPerString.size();

    /*--- If num_vals was taken as optional, it can only be one. ---*/
    if (optionalNumVals > 1)
      SU2_MPI::Error(string("More than one value provided for \"string-value\" pair, in ") + name, CURRENT_FUNCTION);

    strings = new string[size];
    values = new Type[size];

    auto optionIt = optionValue.begin();
    for (unsigned short i = 0; i < size; i++) {
      strings[i].assign(*optionIt);
      ++optionIt;

      values[i] = CStringValuesListHelper<Type>::resize(numVals);
      for (unsigned short j = 0; j < numVals; j++) {
        istringstream ssNd(*optionIt);
        ++optionIt;
        if (!(ssNd >> CStringValuesListHelper<Type>::Access(values[i], j))) {
          return BadValue("\"string + values\"", name);
        }
      }
    }
    return "";
  }

  void SetDefault() override {
    size = 0;  // There is no default value for lists
    numVals = 0;
  }
};

template <class Tenum>
class COptionRiemann : public COptionBase {
 protected:
  map<string, Tenum> m;
  string name;  // identifier for the option
  unsigned short& size;
  string*& marker;
  unsigned short*& field;  // Reference to the field name
  su2double*& var1;
  su2double*& var2;
  su2double**& flowdir;

 public:
  COptionRiemann(string optionFieldName, unsigned short& nMarkerRiemann, string*& markerRiemann,
                 unsigned short*& optionField, const map<string, Tenum> m, su2double*& var1, su2double*& var2,
                 su2double**& flowDir)
      : size(nMarkerRiemann), marker(markerRiemann), field(optionField), var1(var1), var2(var2), flowdir(flowDir) {
    this->name = optionFieldName;
    this->m = m;
  }
  ~COptionRiemann() override{};

  string SetValue(const vector<string>& optionValue) override {
    COptionBase::SetValue(optionValue);
    unsigned short totalVals = optionValue.size();
    if ((totalVals == 1) && (optionValue[0].compare("NONE") == 0)) {
      this->size = 0;
      this->marker = nullptr;
      this->field = nullptr;
      this->var1 = nullptr;
      this->var2 = nullptr;
      this->flowdir = nullptr;
      return "";
    }

    if (totalVals % 7 != 0) {
      string newstring;
      newstring.append(this->name);
      newstring.append(": must have a number of entries divisible by 7");
      this->size = 0;
      this->marker = nullptr;
      this->var1 = nullptr;
      this->var2 = nullptr;
      this->flowdir = nullptr;
      this->field = nullptr;
      return newstring;
    }

    unsigned short nVals = totalVals / 7;
    this->size = nVals;
    this->marker = new string[nVals];
    this->var1 = new su2double[nVals];
    this->var2 = new su2double[nVals];
    this->flowdir = new su2double*[nVals];
    this->field = new unsigned short[nVals];

    for (unsigned long i = 0; i < nVals; i++) {
      this->flowdir[i] = new su2double[3];
    }

    for (unsigned long i = 0; i < nVals; i++) {
      this->marker[i].assign(optionValue[7 * i]);
      // Check to see if the enum value is in the map
      if (this->m.find(optionValue[7 * i + 1]) == m.end()) {
        string str;
        str.append(this->name);
        str.append(": invalid option value ");
        str.append(optionValue[0]);
        str.append(". Check current SU2 options in config_template.cfg.");
        return str;
      }
      Tenum val = this->m[optionValue[7 * i + 1]];
      this->field[i] = val;

      istringstream ss1st(optionValue[7 * i + 2]);
      if (!(ss1st >> this->var1[i])) {
        return BadValue("Riemann", this->name);
      }
      istringstream ss2nd(optionValue[7 * i + 3]);
      if (!(ss2nd >> this->var2[i])) {
        return BadValue("Riemann", this->name);
      }
      istringstream ss3rd(optionValue[7 * i + 4]);
      if (!(ss3rd >> this->flowdir[i][0])) {
        return BadValue("Riemann", this->name);
      }
      istringstream ss4th(optionValue[7 * i + 5]);
      if (!(ss4th >> this->flowdir[i][1])) {
        return BadValue("Riemann", this->name);
      }
      istringstream ss5th(optionValue[7 * i + 6]);
      if (!(ss5th >> this->flowdir[i][2])) {
        return BadValue("Riemann", this->name);
      }
    }

    return "";
  }

  void SetDefault() override {
    this->marker = nullptr;
    this->var1 = nullptr;
    this->var2 = nullptr;
    this->flowdir = nullptr;
    this->size = 0;  // There is no default value for list
  }
};

template <class Tenum>
class COptionWallSpecies : public COptionBase {
 protected:
  map<string, Tenum> m;
  string name;  // identifier for the option
  unsigned short& size;
  string*& marker;
  WallSpeciesType**& field;  // Reference to the field name (now 2D: marker x species)
  su2double**& value;        // Now 2D: marker x species
  unsigned short& nSpeciesPerWall;

 public:
  COptionWallSpecies(string optionFieldName, unsigned short& nMarkerWallSpecies, string*& markerWallSpecies,
                     WallSpeciesType**& optionField, const map<string, Tenum> m, su2double**& value,
                     unsigned short& valNSpeciesPerWall)
      : size(nMarkerWallSpecies),
        marker(markerWallSpecies),
        field(optionField),
        value(value),
        nSpeciesPerWall(valNSpeciesPerWall) {
    this->name = optionFieldName;
    this->m = m;
  }
  ~COptionWallSpecies() override {
    if (marker) {
      delete[] marker;
      marker = nullptr;
    }
    if (field) {
      for (unsigned short i = 0; i < size; i++) {
        delete[] field[i];
      }
      delete[] field;
      field = nullptr;
    }
    if (value) {
      for (unsigned short i = 0; i < size; i++) {
        delete[] value[i];
      }
      delete[] value;
      value = nullptr;
    }
  }

  string SetValue(const vector<string>& optionValue) override {
    COptionBase::SetValue(optionValue);
    unsigned short totalVals = optionValue.size();
    if ((totalVals == 1) && (optionValue[0].compare("NONE") == 0)) {
      this->size = 0;
      this->marker = nullptr;
      this->field = nullptr;
      this->value = nullptr;
      this->nSpeciesPerWall = 0;
      return "";
    }

    /*--- Determine the number of markers and species per marker.
     * Format: marker1, TYPE1, value1, TYPE2, value2, ..., marker2, TYPE1, value1, ...
     * Marker names and TYPE keywords are non-numeric fields, values are numeric.
     * Pattern: marker, (TYPE, value) x N ---*/

    vector<unsigned short> markerIndices;  // Indices where markers start
    vector<unsigned short> speciesCounts;  // Number of species per marker

    // Find all marker positions (strings starting with a letter that are not TYPE keywords)
    for (unsigned short i = 0; i < totalVals; i++) {
      if (!IsNumericToken(optionValue[i])) {
        // Check if this could be a TYPE keyword (i.e., is it in the enum map?)
        if (this->m.find(optionValue[i]) != m.end()) {
          continue;  // This is a TYPE keyword, not a marker
        }
        // This is a marker name
        markerIndices.push_back(i);
      }
    }

    if (markerIndices.empty()) {
      string newstring;
      newstring.append(this->name);
      newstring.append(": no valid markers found");
      return newstring;
    }

    // Calculate number of species for each marker
    for (size_t i = 0; i < markerIndices.size(); i++) {
      unsigned short startIdx = markerIndices[i] + 1;  // Start after marker name
      unsigned short endIdx = (i + 1 < markerIndices.size()) ? markerIndices[i + 1] : totalVals;
      unsigned short entries = endIdx - startIdx;

      // Each species needs 2 entries: TYPE and value
      if (entries % 2 != 0) {
        string newstring;
        newstring.append(this->name);
        newstring.append(": each marker must have pairs of (TYPE, value) entries");
        return newstring;
      }

      speciesCounts.push_back(entries / 2);
    }

    // Check that all markers have the same number of species
    this->nSpeciesPerWall = speciesCounts[0];
    for (auto count : speciesCounts) {
      if (count != this->nSpeciesPerWall) {
        string newstring;
        newstring.append(this->name);
        newstring.append(": all markers must specify the same number of species");
        return newstring;
      }
    }

    // Allocate arrays
    this->size = markerIndices.size();
    this->marker = new string[this->size];
    this->field = new WallSpeciesType*[this->size];
    this->value = new su2double*[this->size];

    for (unsigned short i = 0; i < this->size; i++) {
      this->field[i] = new WallSpeciesType[this->nSpeciesPerWall];
      this->value[i] = new su2double[this->nSpeciesPerWall];
    }

    // Parse the values
    for (unsigned short iMarker = 0; iMarker < this->size; iMarker++) {
      unsigned short markerIdx = markerIndices[iMarker];
      this->marker[iMarker].assign(optionValue[markerIdx]);

      // Parse species data for this marker
      for (unsigned short iSpecies = 0; iSpecies < this->nSpeciesPerWall; iSpecies++) {
        unsigned short typeIdx = markerIdx + 1 + 2 * iSpecies;
        unsigned short valIdx = typeIdx + 1;

        // Check TYPE keyword
        if (this->m.find(optionValue[typeIdx]) == m.end()) {
          string str;
          str.append(this->name);
          str.append(": invalid option value ");
          str.append(optionValue[typeIdx]);
          str.append(". Check current SU2 options in config_template.cfg.");
          return str;
        }

        Tenum val = this->m[optionValue[typeIdx]];
        this->field[iMarker][iSpecies] = val;

        istringstream ssValue(optionValue[valIdx]);
        if (!(ssValue >> this->value[iMarker][iSpecies])) {
          return BadValue("WallSpecies", this->name);
        }
      }
    }

    return "";
  }

  void SetDefault() override {
    this->marker = nullptr;
    this->field = nullptr;
    this->value = nullptr;
    this->size = 0;  // There is no default value for list
    this->nSpeciesPerWall = 0;
  }
};

template <class Tenum>
class COptionGiles : public COptionBase {
  map<string, Tenum> m;
  unsigned short& size;
  string*& marker;
  unsigned short*& field;  // Reference to the fieldname
  string name;             // identifier for the option
  su2double*& var1;
  su2double*& var2;
  su2double**& flowdir;
  su2double*& relfac1;
  su2double*& relfac2;

 public:
  COptionGiles(string optionFieldName, unsigned short& nMarkerGiles, string*& markerGiles, unsigned short*& optionField,
               const map<string, Tenum> m, su2double*& var1, su2double*& var2, su2double**& flowDir,
               su2double*& relfac1, su2double*& relfac2)
      : size(nMarkerGiles),
        marker(markerGiles),
        field(optionField),
        var1(var1),
        var2(var2),
        flowdir(flowDir),
        relfac1(relfac1),
        relfac2(relfac2) {
    this->name = optionFieldName;
    this->m = m;
  }
  ~COptionGiles() override{};

  string SetValue(const vector<string>& optionValue) override {
    COptionBase::SetValue(optionValue);
    unsigned long totalVals = optionValue.size();
    if ((totalVals == 1) && (optionValue[0].compare("NONE") == 0)) {
      this->size = 0;
      this->marker = nullptr;
      this->field = nullptr;
      this->var1 = nullptr;
      this->var2 = nullptr;
      this->flowdir = nullptr;
      this->relfac1 = nullptr;
      this->relfac2 = nullptr;
      return "";
    }

    if (totalVals % 9 != 0) {
      string newstring;
      newstring.append(this->name);
      newstring.append(": must have a number of entries divisible by 9");
      this->size = 0;
      this->marker = nullptr;
      this->var1 = nullptr;
      this->var2 = nullptr;
      this->flowdir = nullptr;
      this->field = nullptr;
      this->relfac1 = nullptr;
      this->relfac2 = nullptr;
      return newstring;
    }

    unsigned long nVals = totalVals / 9;
    this->size = nVals;
    this->marker = new string[nVals];
    this->var1 = new su2double[nVals];
    this->var2 = new su2double[nVals];
    this->flowdir = new su2double*[nVals];
    this->field = new unsigned short[nVals];
    this->relfac1 = new su2double[nVals];
    this->relfac2 = new su2double[nVals];

    for (unsigned int i = 0; i < nVals; i++) {
      this->flowdir[i] = new su2double[3];
    }

    for (unsigned int i = 0; i < nVals; i++) {
      this->marker[i].assign(optionValue[9 * i]);
      // Check to see if the enum value is in the map
      if (this->m.find(optionValue[9 * i + 1]) == m.end()) {
        string str;
        str.append(this->name);
        str.append(": invalid option value ");
        str.append(optionValue[0]);
        str.append(". Check current SU2 options in config_template.cfg.");
        return str;
      }
      Tenum val = this->m[optionValue[9 * i + 1]];
      this->field[i] = val;

      istringstream ss1st(optionValue[9 * i + 2]);
      if (!(ss1st >> this->var1[i])) {
        return BadValue("Giles BC", this->name);
      }
      istringstream ss2nd(optionValue[9 * i + 3]);
      if (!(ss2nd >> this->var2[i])) {
        return BadValue("Giles BC", this->name);
      }
      istringstream ss3rd(optionValue[9 * i + 4]);
      if (!(ss3rd >> this->flowdir[i][0])) {
        return BadValue("Giles BC", this->name);
      }
      istringstream ss4th(optionValue[9 * i + 5]);
      if (!(ss4th >> this->flowdir[i][1])) {
        return BadValue("Giles BC", this->name);
      }
      istringstream ss5th(optionValue[9 * i + 6]);
      if (!(ss5th >> this->flowdir[i][2])) {
        return BadValue("Giles BC", this->name);
      }
      istringstream ss6th(optionValue[9 * i + 7]);
      if (!(ss6th >> this->relfac1[i])) {
        return BadValue("Giles BC", this->name);
      }
      istringstream ss7th(optionValue[9 * i + 8]);
      if (!(ss7th >> this->relfac2[i])) {
        return BadValue("Giles BC", this->name);
      }
    }

    return "";
  }

  void SetDefault() override {
    this->marker = nullptr;
    this->var1 = nullptr;
    this->var2 = nullptr;
    this->relfac1 = nullptr;
    this->relfac2 = nullptr;
    this->flowdir = nullptr;
    this->size = 0;  // There is no default value for list
  }
};

class COptionExhaust : public COptionBase {
  string name;  // identifier for the option
  unsigned short& size;
  string*& marker;
  su2double*& ttotal;
  su2double*& ptotal;

 public:
  COptionExhaust(string optionFieldName, unsigned short& nMarkerExhaust, string*& markerExhaust, su2double*& valTtotal,
                 su2double*& valPtotal)
      : name(optionFieldName), size(nMarkerExhaust), marker(markerExhaust), ttotal(valTtotal), ptotal(valPtotal) {
    size = 0;
    marker = nullptr;
    ttotal = nullptr;
    ptotal = nullptr;
  }

  ~COptionExhaust() override {
    delete[] marker;
    delete[] ttotal;
    delete[] ptotal;
    marker = nullptr;
    ttotal = nullptr;
    ptotal = nullptr;
  }

  string SetValue(const vector<string>& optionValue) override {
    COptionBase::SetValue(optionValue);
    const unsigned short totalVals = optionValue.size();
    if ((totalVals == 1) && (optionValue[0].compare("NONE") == 0)) {
      return "";
    }
    if (totalVals % 3 != 0) {
      return name + ": must have a number of entries divisible by 3";
    }

    const unsigned short nVals = totalVals / 3;
    size = nVals;
    marker = new string[nVals];
    ttotal = new su2double[nVals];
    ptotal = new su2double[nVals];

    for (unsigned short i = 0; i < nVals; i++) {
      this->marker[i].assign(optionValue[3 * i]);

      istringstream ss1st(optionValue[3 * i + 1]);
      if (!(ss1st >> ttotal[i])) return BadValue("exhaust fixed", name);

      istringstream ss2nd(optionValue[3 * i + 2]);
      if (!(ss2nd >> ptotal[i])) return BadValue("exhaust fixed", name);
    }
    return "";
  }

  void SetDefault() override {}
};

class COptionPeriodic : public COptionBase {
  string name;  // identifier for the option
  unsigned short& size;
  string*& markerBound;
  string*& markerDonor;
  su2double**& rotCenter;
  su2double**& rotAngles;
  su2double**& translation;

 public:
  COptionPeriodic(const string optionFieldName, unsigned short& nMarkerPerBound, string*& markerPerBound,
                  string*& markerPerDonor, su2double**& valRotCenter, su2double**& valRotAngles,
                  su2double**& valTranslation)
      : name(optionFieldName),
        size(nMarkerPerBound),
        markerBound(markerPerBound),
        markerDonor(markerPerDonor),
        rotCenter(valRotCenter),
        rotAngles(valRotAngles),
        translation(valTranslation) {
    size = 0;
    COptionPeriodic::SetDefault();
  }

  ~COptionPeriodic() override {
    delete[] markerBound;
    delete[] markerDonor;
    for (unsigned short i = 0; i < size; ++i) {
      delete[] rotCenter[i];
      delete[] rotAngles[i];
      delete[] translation[i];
    }
    delete[] rotCenter;
    delete[] rotAngles;
    delete[] translation;
    COptionPeriodic::SetDefault();
  }

  string SetValue(const vector<string>& optionValue) override {
    COptionBase::SetValue(optionValue);
    const int modNum = 11;

    const unsigned short totalVals = optionValue.size();
    if ((totalVals == 1) && (optionValue[0].compare("NONE") == 0)) {
      return "";
    }
    if (totalVals % modNum != 0) {
      return name + ": must have a number of entries divisible by 11";
    }

    const unsigned short nVals = 2 * (totalVals / modNum);  // "2" to account for periodic and donor
    size = nVals;
    markerBound = new string[nVals];
    markerDonor = new string[nVals];
    rotCenter = new su2double*[nVals];
    rotAngles = new su2double*[nVals];
    translation = new su2double*[nVals];
    for (unsigned short i = 0; i < nVals; i++) {
      rotCenter[i] = new su2double[3];
      rotAngles[i] = new su2double[3];
      translation[i] = new su2double[3];
    }

    const su2double deg2rad = PI_NUMBER / 180.0;

    bool err = false;

    auto getval = [&](unsigned short i, unsigned short j) {
      istringstream ss(optionValue[modNum * i + j]);
      su2double val;
      if (!(ss >> val)) err = true;
      return val;
    };

    for (unsigned short i = 0; i < nVals / 2; i++) {
      markerBound[i].assign(optionValue[modNum * i]);
      markerDonor[i].assign(optionValue[modNum * i + 1]);
      /*--- Mirror the connection between markers. ---*/
      markerBound[i + nVals / 2] = markerDonor[i];
      markerDonor[i + nVals / 2] = markerBound[i];

      rotCenter[i][0] = rotCenter[i + nVals / 2][0] = getval(i, 2);
      rotCenter[i][1] = rotCenter[i + nVals / 2][1] = getval(i, 3);
      rotCenter[i][2] = rotCenter[i + nVals / 2][2] = getval(i, 4);

      rotAngles[i][0] = rotAngles[i + nVals / 2][0] = getval(i, 5) * deg2rad;
      rotAngles[i][1] = rotAngles[i + nVals / 2][1] = getval(i, 6) * deg2rad;
      rotAngles[i][2] = rotAngles[i + nVals / 2][2] = getval(i, 7) * deg2rad;

      translation[i][0] = translation[i + nVals / 2][0] = getval(i, 8);
      translation[i][1] = translation[i + nVals / 2][1] = getval(i, 9);
      translation[i][2] = translation[i + nVals / 2][2] = getval(i, 10);

      /*--- Mirror the rotational angles and translation vector (rotational center does not need to move). ---*/
      rotAngles[i + nVals / 2][0] *= -1;
      rotAngles[i + nVals / 2][1] *= -1;
      rotAngles[i + nVals / 2][2] *= -1;
      translation[i + nVals / 2][0] *= -1;
      translation[i + nVals / 2][1] *= -1;
      translation[i + nVals / 2][2] *= -1;

      if (err) return BadValue("periodic", name);
    }

    return "";
  }

  void SetDefault() override {
    markerBound = nullptr;
    markerDonor = nullptr;
    rotCenter = nullptr;
    rotAngles = nullptr;
    translation = nullptr;
  }
};

class COptionTurboPerformance : public COptionBase {
  string name;  // identifier for the option
  unsigned short& size;
  string*& markerTurboIn;
  string*& markerTurboOut;
  string*& markers;

 public:
  COptionTurboPerformance(const string optionFieldName, unsigned short& nMarkerTurboPerf, string*& markerTurboBoundIn,
                          string*& markerTurboBoundOut, string*& markerTurbomachinery)
      : size(nMarkerTurboPerf),
        markerTurboIn(markerTurboBoundIn),
        markerTurboOut(markerTurboBoundOut),
        markers(markerTurbomachinery) {
    this->name = optionFieldName;
  }

  ~COptionTurboPerformance() override{};
  string SetValue(const vector<string>& optionValue) override {
    COptionBase::SetValue(optionValue);
    const int modNum = 2;

    unsigned long totalVals = optionValue.size();
    if ((totalVals == 1) && (optionValue[0].compare("NONE") == 0)) {
      this->size = 0;
      this->markerTurboIn = nullptr;
      this->markerTurboOut = nullptr;
      this->markers = nullptr;
      return "";
    }

    if (totalVals % modNum != 0) {
      string newstring;
      newstring.append(this->name);
      newstring.append(": must have a number of entries divisible by 2");
      this->size = 0;
      this->markerTurboIn = nullptr;
      this->markerTurboOut = nullptr;
      this->markers = nullptr;
      ;
      return newstring;
    }

    this->markers = new string[totalVals];
    for (unsigned long i = 0; i < totalVals; i++) {
      this->markers[i].assign(optionValue[i]);
    }

    unsigned long nVals = totalVals / modNum;
    this->size = nVals;
    this->markerTurboIn = new string[nVals];
    this->markerTurboOut = new string[nVals];
    for (unsigned long i = 0; i < nVals; i++) {
      this->markerTurboIn[i].assign(optionValue[modNum * i]);
      this->markerTurboOut[i].assign(optionValue[modNum * i + 1]);
    }

    return "";
  }

  void SetDefault() override {
    this->size = 0;
    this->markerTurboIn = nullptr;
    this->markerTurboOut = nullptr;
    this->markers = nullptr;
  }
};

class COptionPython : public COptionBase {
  string name;

 public:
  COptionPython(const string name) { this->name = name; }
  ~COptionPython() override{};
  // No checking happens with python options
  string SetValue(const vector<string>& optionValue) override {
    COptionBase::SetValue(optionValue);
    return "";
  }
  // No defaults with python options
  void SetDefault() override { return; };
};

class COptionActDisk : public COptionBase {
  string name;  // identifier for the option
  unsigned short& inletSize;
  unsigned short& outletSize;
  string*& markerInlet;
  string*& markerOutlet;
  su2double**& pressJump;
  su2double**& tempJump;
  su2double**& omega;

 public:
  COptionActDisk(const string name, unsigned short& nMarkerActDiskInlet, unsigned short& nMarkerActDiskOutlet,
                 string*& markerActDiskInlet, string*& markerActDiskOutlet, su2double**& actDiskPressJump,
                 su2double**& actDiskTempJump, su2double**& actDiskOmega)
      : inletSize(nMarkerActDiskInlet),
        outletSize(nMarkerActDiskOutlet),
        markerInlet(markerActDiskInlet),
        markerOutlet(markerActDiskOutlet),
        pressJump(actDiskPressJump),
        tempJump(actDiskTempJump),
        omega(actDiskOmega) {
    this->name = name;
  }

  ~COptionActDisk() override {
    for (int i = 0; i < this->inletSize; i++) {
      if (this->pressJump) delete[] this->pressJump[i];
      if (this->tempJump) delete[] this->tempJump[i];
      if (this->omega) delete[] this->omega[i];
    }
    delete[] pressJump;
    delete[] tempJump;
    delete[] omega;

    delete[] markerInlet;
    delete[] markerOutlet;

    SetDefault();
  }

  string SetValue(const vector<string>& optionValue) override {
    COptionBase::SetValue(optionValue);
    const int modNum = 8;
    unsigned short totalVals = optionValue.size();
    if ((totalVals == 1) && (optionValue[0].compare("NONE") == 0)) {
      this->SetDefault();
      return "";
    }

    if (totalVals % modNum != 0) {
      string newstring;
      newstring.append(this->name);
      newstring.append(": must have a number of entries divisible by 8");
      this->SetDefault();
      return newstring;
    }

    unsigned short nVals = totalVals / modNum;
    this->inletSize = nVals;
    this->outletSize = nVals;
    this->markerInlet = new string[this->inletSize];
    this->markerOutlet = new string[this->outletSize];

    this->pressJump = new su2double*[this->inletSize];
    this->tempJump = new su2double*[this->inletSize];
    this->omega = new su2double*[this->inletSize];
    for (int i = 0; i < this->inletSize; i++) {
      this->pressJump[i] = new su2double[2];
      this->tempJump[i] = new su2double[2];
      this->omega[i] = new su2double[2];
    }

    string tname = "actuator disk";

    for (int i = 0; i < this->inletSize; i++) {
      this->markerInlet[i].assign(optionValue[modNum * i]);
      this->markerOutlet[i].assign(optionValue[modNum * i + 1]);
      istringstream ss1st(optionValue[modNum * i + 2]);
      if (!(ss1st >> this->pressJump[i][0])) {
        return BadValue(tname, this->name);
      }
      istringstream ss2nd(optionValue[modNum * i + 3]);
      if (!(ss2nd >> this->tempJump[i][0])) {
        return BadValue(tname, this->name);
      }
      istringstream ss3rd(optionValue[modNum * i + 4]);
      if (!(ss3rd >> this->omega[i][0])) {
        return BadValue(tname, this->name);
      }
      istringstream ss4th(optionValue[modNum * i + 5]);
      if (!(ss4th >> this->pressJump[i][1])) {
        return BadValue(tname, this->name);
      }
      istringstream ss5th(optionValue[modNum * i + 6]);
      if (!(ss5th >> this->tempJump[i][1])) {
        return BadValue(tname, this->name);
      }
      istringstream ss6th(optionValue[modNum * i + 7]);
      if (!(ss6th >> this->omega[i][1])) {
        return BadValue(tname, this->name);
      }
    }
    return "";
  }
  void SetDefault() override {
    this->inletSize = 0;
    this->outletSize = 0;
    this->markerInlet = nullptr;
    this->markerOutlet = nullptr;
    this->pressJump = nullptr;
    this->tempJump = nullptr;
    this->omega = nullptr;
  }
};

class COptionWallFunction : public COptionBase {
  string name;  // identifier for the option
  unsigned short& nMarkers;
  string*& markers;
  WallFunctions*& walltype;
  unsigned short**& intInfo;
  su2double**& doubleInfo;

 public:
  COptionWallFunction(const string nameWF, unsigned short& nMarkerWF, string*& markerWF, WallFunctions*& typeWF,
                      unsigned short**& intInfoWF, su2double**& doubleInfoWF)
      : name(nameWF),
        nMarkers(nMarkerWF),
        markers(markerWF),
        walltype(typeWF),
        intInfo(intInfoWF),
        doubleInfo(doubleInfoWF) {
    nMarkers = 0;
    COptionWallFunction::SetDefault();
  }

  ~COptionWallFunction() override {
    delete[] markers;
    delete[] walltype;
    for (unsigned short i = 0; i < nMarkers; ++i) {
      delete[] intInfo[i];
      delete[] doubleInfo[i];
    }
    delete[] intInfo;
    delete[] doubleInfo;
    COptionWallFunction::SetDefault();
  }

  string SetValue(const vector<string>& optionValue) override {
    COptionBase::SetValue(optionValue);
    /*--- First check if NONE is specified. ---*/
    const unsigned short totalSize = optionValue.size();
    if ((totalSize == 1) && (optionValue[0].compare("NONE") == 0)) {
      return "";
    }

    /*--- Determine the number of markers, for which a wall
          function treatment has been specified. ---*/
    unsigned short counter = 0, nVals = 0;
    while (counter < totalSize) {
      /* Update the counter for the number of markers specified
         and store the current index for possible error messages. */
      ++nVals;
      const unsigned short indMarker = counter;

      /* Check if a wall function type has been specified for this marker.
         If not, create an error message and return. */
      ++counter;
      const unsigned short indWallType = counter;
      auto typeWF = WallFunctions::NONE;
      bool validWF = true;
      if (counter == totalSize)
        validWF = false;
      else {
        map<string, WallFunctions>::const_iterator it;
        it = WALL_FUNCTIONS_MAP.find(optionValue[counter]);
        if (it == WALL_FUNCTIONS_MAP.end())
          validWF = false;
        else
          typeWF = it->second;
      }

      if (!validWF) {
        string newstring;
        newstring.append(this->name);
        newstring.append(": Invalid wall function type, ");
        newstring.append(optionValue[counter]);
        newstring.append(", encountered for marker ");
        newstring.append(optionValue[indMarker]);
        return newstring;
      }

      /* Update the counter, as the wall function type is valid. */
      ++counter;

      /*--- For some wall function types some additional info
            must be specified. Hence the counter must be updated
            accordingly. ---*/
      switch (typeWF) {
        case WallFunctions::EQUILIBRIUM_MODEL:
          counter += 3;
          break;
        case WallFunctions::NONEQUILIBRIUM_MODEL:
          counter += 2;
          break;
        case WallFunctions::LOGARITHMIC_MODEL:
          counter += 3;
          break;
        default:
          break;
      }

      /* In case the counter is larger than totalSize, the data for
         this wall function type has not been specified correctly. */
      if (counter > totalSize) {
        string newstring;
        newstring.append(this->name);
        newstring.append(", marker ");
        newstring.append(optionValue[indMarker]);
        newstring.append(", wall function type ");
        newstring.append(optionValue[indWallType]);
        newstring.append(": Additional information is missing.");
        return newstring;
      }
    }

    /* Allocate the memory to store the data for the wall function markers. */
    this->nMarkers = nVals;
    this->markers = new string[nVals];
    this->walltype = new WallFunctions[nVals];
    this->intInfo = new unsigned short*[nVals]();
    this->doubleInfo = new su2double*[nVals]();

    /*--- Loop over the wall markers and store the info in the
          appropriate arrays. ---*/
    counter = 0;
    for (unsigned short i = 0; i < nVals; i++) {
      /* Set the name of the wall function marker. */
      this->markers[i].assign(optionValue[counter++]);

      /* Determine the wall function type. As their validaties have
         already been tested, there is no need to do so again. */
      map<string, WallFunctions>::const_iterator it;
      it = WALL_FUNCTIONS_MAP.find(optionValue[counter++]);

      this->walltype[i] = it->second;

      /*--- For some wall function types, some additional info
            is needed, which is extracted from optionValue. ---*/
      switch (this->walltype[i]) {
        case WallFunctions::EQUILIBRIUM_MODEL: {
          /* LES equilibrium wall model. The exchange distance, stretching
             factor and number of points in the wall model must be specified. */
          this->intInfo[i] = new unsigned short[1];
          this->doubleInfo[i] = new su2double[2];

          istringstream ss1st(optionValue[counter++]);
          if (!(ss1st >> this->doubleInfo[i][0])) {
            return BadValue("su2double", this->name);
          }

          istringstream ss2nd(optionValue[counter++]);
          if (!(ss2nd >> this->doubleInfo[i][1])) {
            return BadValue("su2double", this->name);
          }

          istringstream ss3rd(optionValue[counter++]);
          if (!(ss3rd >> this->intInfo[i][0])) {
            return BadValue("unsigned short", this->name);
          }

          break;
        }

        case WallFunctions::NONEQUILIBRIUM_MODEL: {
          /* LES non-equilibrium model. The RANS turbulence model and
             the exchange distance need to be specified. */
          this->intInfo[i] = new unsigned short[1];
          this->doubleInfo[i] = new su2double[1];

          /* Check for a valid RANS turbulence model. */
          map<string, TurbModel>::const_iterator iit;
          iit = TURB_MODEL_MAP.find(optionValue[counter++]);
          if (iit == TURB_MODEL_MAP.end()) {
            string newstring;
            newstring.append(this->name);
            newstring.append(", marker ");
            newstring.append(this->markers[i]);
            newstring.append(", wall function type ");
            newstring.append(optionValue[counter - 2]);
            newstring.append(": Invalid RANS turbulence model, ");
            newstring.append(optionValue[counter - 1]);
            newstring.append(", specified");
            return newstring;
          }

          /* Extract the exchange distance. */
          istringstream ss1st(optionValue[counter++]);
          if (!(ss1st >> this->doubleInfo[i][0])) {
            return BadValue("su2double", this->name);
          }

          break;
        }
        case WallFunctions::LOGARITHMIC_MODEL: {
          /* LES Logarithmic law-of-the-wall model. The exchange distance, stretching
           factor and number of points in the wall model must be specified. */
          this->intInfo[i] = new unsigned short[1];
          this->doubleInfo[i] = new su2double[2];

          istringstream ss1st(optionValue[counter++]);
          if (!(ss1st >> this->doubleInfo[i][0])) {
            return BadValue("su2double", this->name);
          }

          istringstream ss2nd(optionValue[counter++]);
          if (!(ss2nd >> this->doubleInfo[i][1])) {
            return BadValue("su2double", this->name);
          }

          istringstream ss3rd(optionValue[counter++]);
          if (!(ss3rd >> this->intInfo[i][0])) {
            return BadValue("unsigned short", this->name);
          }

          break;
        }

        default:  // Just to avoid a compiler warning.
          break;
      }
    }

    // Need to return something...
    return "";
  }

  void SetDefault() override {
    markers = nullptr;
    walltype = nullptr;
    intInfo = nullptr;
    doubleInfo = nullptr;
  }
};
