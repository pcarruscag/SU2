/*!
 * \file CSurfaceMovement.cpp
 * \brief Subroutines for moving mesh surface elements
 * \author F. Palacios, T. Economon, S. Padron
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

#include "../../include/grid_movement/CSurfaceMovement.hpp"
#include "../../include/toolboxes/C1DInterpolation.hpp"
#include "../../include/toolboxes/geometry_toolbox.hpp"

CSurfaceMovement::CSurfaceMovement() : CGridMovement() {
  size = SU2_MPI::GetSize();
  rank = SU2_MPI::GetRank();

  ffdBox = nullptr;
  nFFDBox = 0;
  nLevel = 0;
  ffdBoxDefinition = false;
}

CSurfaceMovement::~CSurfaceMovement() {
  if (ffdBox != nullptr) {
    for (unsigned int iFFDBox = 0; iFFDBox < MAX_NUMBER_FFD; ++iFFDBox) {
      if (ffdBox[iFFDBox] != nullptr) delete ffdBox[iFFDBox];
    }
    delete[] ffdBox;
    ffdBox = nullptr;
  }
}

vector<vector<su2double> > CSurfaceMovement::SetSurfaceDeformation(CGeometry* geometry, CConfig* config) {
  unsigned short iFFDBox, iDV, iLevel, iChild, iParent, jFFDBox, iMarker;
  unsigned short degreeUnitary[] = {1, 1, 1}, bSplineUnitary[] = {2, 2, 2};
  su2double maxDiff, currentScale, ratio, newScale;
  string ffdBoxTag;
  bool allmoving;

  const bool cylindrical = (config->GetFFDCoordSystem() == CYLINDRICAL);
  const bool spherical = (config->GetFFDCoordSystem() == SPHERICAL);
  const bool polar = (config->GetFFDCoordSystem() == POLAR);
  const bool cartesian = (config->GetFFDCoordSystem() == CARTESIAN);
  const su2double boundLimit = config->GetOptLineSearchBound();

  vector<vector<su2double> > totaldeformation;

  /*--- Setting the Free Form Deformation ---*/

  if (config->GetDesignVariable(0) == FFD_SETTING) {
    /*--- Definition of the FFD deformation class ---*/

    /*--- As this method might be called multiple times, properly delete old objects before allocating new ones. ---*/
    if (ffdBox != nullptr) {
      for (iFFDBox = 0; iFFDBox < MAX_NUMBER_FFD; ++iFFDBox) {
        if (ffdBox[iFFDBox] != nullptr) delete ffdBox[iFFDBox];
      }
      delete[] ffdBox;
      ffdBox = nullptr;
    }

    ffdBox = new CFreeFormDefBox*[MAX_NUMBER_FFD]();

    /*--- Read the FFD information from the config file ---*/

    ReadFFDInfo(geometry, config, ffdBox);

    /*--- If there is a FFDBox in the input file ---*/

    if (nFFDBox != 0) {
      /*--- if polar coordinates, trnasform the corner to polar ---*/

      if (cylindrical) {
        for (iFFDBox = 0; iFFDBox < GetnFFDBox(); iFFDBox++) {
          ffdBox[iFFDBox]->SetCart2CylCornerPoints(config);
        }
      } else if (spherical || polar) {
        for (iFFDBox = 0; iFFDBox < GetnFFDBox(); iFFDBox++) {
          ffdBox[iFFDBox]->SetCart2SpheCornerPoints(config);
        }
      }

      /*--- If the FFDBox was not defined in the input file ---*/

      if ((rank == MASTER_NODE) && (GetnFFDBox() != 0)) {
        if (cartesian)
          cout << endl << "----------------- FFD technique (cartesian -> parametric) ---------------" << endl;
        else if (cylindrical)
          cout << endl << "----------------- FFD technique (cylinder -> parametric) ---------------" << endl;
        else if (spherical)
          cout << endl << "----------------- FFD technique (spherical -> parametric) ---------------" << endl;
        else if (polar)
          cout << endl << "----------------- FFD technique (polar -> parametric) ---------------" << endl;
      }

      /*--- Create a unitary FFDBox as baseline for other FFDBoxes shapes ---*/

      CFreeFormDefBox ffdBoxUnitary(degreeUnitary, bSplineUnitary, BEZIER);
      ffdBoxUnitary.SetUnitCornerPoints();

      /*--- Compute the control points of the unitary box, in this case the degree is 1 and the order is 2 ---*/

      ffdBoxUnitary.SetControlPointsParallelepiped();

      for (iFFDBox = 0; iFFDBox < GetnFFDBox(); iFFDBox++) {
        /*--- Compute the support control points for the final FFD using the unitary box ---*/

        ffdBoxUnitary.SetSupportCP(ffdBox[iFFDBox]);

        /*--- Compute control points in the support box ---*/

        ffdBoxUnitary.SetSupportCPChange(ffdBox[iFFDBox]);

        /*--- Compute the parametric coordinates, it also find the points in
         the FFDBox using the parametrics coordinates ---*/

        SetParametricCoord(geometry, config, ffdBox[iFFDBox], iFFDBox);

        /*--- If polar coordinates, transform the corners and control points to cartesians ---*/

        if (cylindrical) {
          ffdBox[iFFDBox]->SetCyl2CartCornerPoints(config);
          ffdBox[iFFDBox]->SetCyl2CartControlPoints(config);
        } else if (spherical || polar) {
          ffdBox[iFFDBox]->SetSphe2CartCornerPoints(config);
          ffdBox[iFFDBox]->SetSphe2CartControlPoints(config);
        }
      }
      /*--- Output original FFD FFDBox ---*/

      if (rank == MASTER_NODE) {
        for (unsigned short iFile = 0; iFile < config->GetnVolumeOutputFiles(); iFile++) {
          auto fileFormat = config->GetVolumeOutputFiles();
          if (IsParaview(fileFormat[iFile])) {
            cout << "Writing a Paraview file of the FFD boxes." << endl;
            for (iFFDBox = 0; iFFDBox < GetnFFDBox(); iFFDBox++) {
              ffdBox[iFFDBox]->SetParaview(geometry, iFFDBox, true);
            }
          } else if (IsTecplot(fileFormat[iFile])) {
            cout << "Writing a Tecplot file of the FFD boxes." << endl;
            for (iFFDBox = 0; iFFDBox < GetnFFDBox(); iFFDBox++) {
              ffdBox[iFFDBox]->SetTecplot(geometry, iFFDBox, true);
            }
          } else if (fileFormat[iFile] == OutputType::CGNS) {
            cout << "Writing a CGNS file of the FFD boxes." << endl;
            for (iFFDBox = 0; iFFDBox < GetnFFDBox(); iFFDBox++) {
              ffdBox[iFFDBox]->SetCGNS(geometry, iFFDBox, true);
            }
          }
        }
      }
    }

    else {
      SU2_MPI::Error("There are no FFD boxes in the mesh file!!", CURRENT_FUNCTION);
    }
  }

  /*--- Free Form deformation based ---*/

  if ((config->GetDesignVariable(0) == FFD_CONTROL_POINT_2D) || (config->GetDesignVariable(0) == FFD_CAMBER_2D) ||
      (config->GetDesignVariable(0) == FFD_THICKNESS_2D) || (config->GetDesignVariable(0) == FFD_CONTROL_POINT) ||
      (config->GetDesignVariable(0) == FFD_NACELLE) || (config->GetDesignVariable(0) == FFD_GULL) ||
      (config->GetDesignVariable(0) == FFD_TWIST) || (config->GetDesignVariable(0) == FFD_ROTATION) ||
      (config->GetDesignVariable(0) == FFD_CONTROL_SURFACE) || (config->GetDesignVariable(0) == FFD_CAMBER) ||
      (config->GetDesignVariable(0) == FFD_THICKNESS) || (config->GetDesignVariable(0) == FFD_ANGLE_OF_ATTACK)) {
    /*--- Definition of the FFD deformation class ---*/

    /*--- As this method might be called multiple times, properly delete old objects before allocating new ones. ---*/
    if (ffdBox != nullptr) {
      for (iFFDBox = 0; iFFDBox < MAX_NUMBER_FFD; ++iFFDBox) {
        if (ffdBox[iFFDBox] != nullptr) delete ffdBox[iFFDBox];
      }
      delete[] ffdBox;
      ffdBox = nullptr;
    }

    ffdBox = new CFreeFormDefBox*[MAX_NUMBER_FFD]();

    /*--- Read the FFD information from the grid file ---*/

    ReadFFDInfo(geometry, config, ffdBox, config->GetMeshFileName());

    /*--- If there is a FFDBox in the input file ---*/

    if (nFFDBox != 0) {
      /*--- If the FFDBox was not defined in the input file ---*/

      if (!GetFFDBoxDefinition()) {
        SU2_MPI::Error(
            string("There is not FFD box definition in the mesh file,\n") + string("run DV_KIND=FFD_SETTING first !!"),
            CURRENT_FUNCTION);
      }

      /* --- Check if the FFD boxes referenced in the design variable definition can be found --- */

      for (iDV = 0; iDV < config->GetnDV(); iDV++) {
        if (!CheckFFDBoxDefinition(config, iDV)) {
          SU2_MPI::Error(string("There is no FFD box with tag \"") + config->GetFFDTag(iDV) +
                             string("\" defined in the mesh file.\n") +
                             string("Check the definition of the design variables and/or the FFD settings !!"),
                         CURRENT_FUNCTION);
        }
      }

      /*--- Check that the user has specified a non-zero number of surfaces to move with DV_MARKER. ---*/

      if (config->GetnMarkerDV() == 0) {
        SU2_MPI::Error(string("No markers are specified in DV_MARKER, so no deformation will occur.\n") +
                           string("List markers to be deformed in DV_MARKER."),
                       CURRENT_FUNCTION);
      }

      /*--- Output original FFD FFDBox ---*/

      if ((rank == MASTER_NODE) && (config->GetKindSU2() != Su2Component::SU2_DOT)) {
        for (unsigned short iFile = 0; iFile < config->GetnVolumeOutputFiles(); iFile++) {
          auto fileFormat = config->GetVolumeOutputFiles();

          if (IsParaview(fileFormat[iFile])) {
            cout << "Writing a Paraview file of the FFD boxes." << endl;
            for (iFFDBox = 0; iFFDBox < GetnFFDBox(); iFFDBox++) {
              ffdBox[iFFDBox]->SetParaview(geometry, iFFDBox, true);
            }
          } else if (IsTecplot(fileFormat[iFile])) {
            cout << "Writing a Tecplot file of the FFD boxes." << endl;
            for (iFFDBox = 0; iFFDBox < GetnFFDBox(); iFFDBox++) {
              ffdBox[iFFDBox]->SetTecplot(geometry, iFFDBox, true);
            }
          } else if (fileFormat[iFile] == OutputType::CGNS) {
            cout << "Writing a CGNS file of the FFD boxes." << endl;
            for (iFFDBox = 0; iFFDBox < GetnFFDBox(); iFFDBox++) {
              ffdBox[iFFDBox]->SetCGNS(geometry, iFFDBox, true);
            }
          }
        }
      }

      /*--- If polar FFD, change the coordinates system ---*/

      if (cylindrical) {
        for (iFFDBox = 0; iFFDBox < GetnFFDBox(); iFFDBox++) {
          ffdBox[iFFDBox]->SetCart2CylCornerPoints(config);
          ffdBox[iFFDBox]->SetCart2CylControlPoints(config);
        }
      } else if (spherical || polar) {
        for (iFFDBox = 0; iFFDBox < GetnFFDBox(); iFFDBox++) {
          ffdBox[iFFDBox]->SetCart2SpheCornerPoints(config);
          ffdBox[iFFDBox]->SetCart2SpheControlPoints(config);
        }
      }

      /*--- Apply the deformation to the orifinal FFD box ---*/

      if ((rank == MASTER_NODE) && (GetnFFDBox() != 0))
        cout << endl << "----------------- FFD technique (parametric -> cartesian) ---------------" << endl;

      /*--- Loop over all the FFD boxes levels ---*/

      for (iLevel = 0; iLevel < GetnLevel(); iLevel++) {
        /*--- Loop over all FFD FFDBoxes ---*/

        for (iFFDBox = 0; iFFDBox < GetnFFDBox(); iFFDBox++) {
          /*--- Check the level of the FFD box ---*/

          if (ffdBox[iFFDBox]->GetLevel() == iLevel) {
            /*--- Check the dimension of the FFD compared with the design variables ---*/

            if (rank == MASTER_NODE) cout << "Checking FFD box dimension." << endl;
            CheckFFDDimension(geometry, config, ffdBox[iFFDBox], iFFDBox);

            /*--- Compute intersections of the FFD box with the surface to eliminate design
             variables and satisfy surface continuity ---*/

            if (rank == MASTER_NODE) cout << "Checking FFD box intersections with the solid surfaces." << endl;
            CheckFFDIntersections(geometry, config, ffdBox[iFFDBox], iFFDBox);

            /*--- Compute the parametric coordinates of the child box
             control points (using the parent FFDBox)  ---*/

            for (iChild = 0; iChild < ffdBox[iFFDBox]->GetnChildFFDBox(); iChild++) {
              ffdBoxTag = ffdBox[iFFDBox]->GetChildFFDBoxTag(iChild);
              for (jFFDBox = 0; jFFDBox < GetnFFDBox(); jFFDBox++)
                if (ffdBoxTag == ffdBox[jFFDBox]->GetTag()) break;
              SetParametricCoordCP(geometry, config, ffdBox[iFFDBox], ffdBox[jFFDBox]);
            }

            /*--- Update the parametric coordinates if it is a child FFDBox ---*/

            if (iLevel > 0) UpdateParametricCoord(geometry, config, ffdBox[iFFDBox], iFFDBox);

            /*--- Apply the design variables to the control point position ---*/
            ApplyDesignVariables(geometry, config, ffdBox, iFFDBox);

            /*--- Recompute cartesian coordinates using the new control point location ---*/

            maxDiff = SetCartesianCoord(geometry, config, ffdBox[iFFDBox], iFFDBox, false);

            if ((maxDiff > boundLimit) && (config->GetKindSU2() == Su2Component::SU2_DEF)) {
              if (rank == MASTER_NODE)
                cout << "Out-of-bounds, re-adjusting scale factor to safisfy line search limit." << endl;

              currentScale = config->GetOptRelaxFactor();
              ratio = (boundLimit / maxDiff);
              newScale = currentScale * (ratio - 1.0);
              config->SetOptRelaxFactor(newScale);

              /*--- Apply the design variables to the control point position ---*/
              ApplyDesignVariables(geometry, config, ffdBox, iFFDBox);

              /*--- Recompute cartesian coordinates using the new control point location ---*/

              maxDiff = SetCartesianCoord(geometry, config, ffdBox[iFFDBox], iFFDBox, false);
            }

            /*--- Set total deformation values in config ---*/
            if (config->GetKindSU2() == Su2Component::SU2_DEF) {
              totaldeformation.resize(config->GetnDV());
              for (iDV = 0; iDV < config->GetnDV(); iDV++) {
                totaldeformation[iDV].resize(config->GetnDVValue(iDV));
                for (auto iDVValue = 0u; iDVValue < config->GetnDVValue(iDV); iDVValue++) {
                  totaldeformation[iDV][iDVValue] = config->GetDVValue(iDV, iDVValue);
                }
              }

              /*--- Get parameters for FFD self-intersection prevention ---*/
              bool ffdIntPrev;
              unsigned short ffdIntPrevMaxIter, ffdIntPrevMaxDepth;

              tie(ffdIntPrev, ffdIntPrevMaxIter, ffdIntPrevMaxDepth) = config->GetFFDIntPrev();

              /*--- Calculate Jacobian determinant for FFD-deformation to check for self-intersection in FFD box.
              Procedure from J.E. Gain & N.A. Dodgson, "Preventing Self-Intersection under Free Form Deformation".
              IEEE transactions on Visualization and Computer Graphics, vol. 7 no. 4. October-December 2001 ---*/
              unsigned long nNegativeDeterminants = 0, nNegativeDeterminantsPrevious;
              su2double deformationDifference = 1.0, deformationFactor = 1.0;

              if (ffdIntPrev) {
                nNegativeDeterminants = CalculateJacobianDeterminant(geometry, config, ffdBox[iFFDBox]);
              }

              /*--- If enabled: start recursive procedure to decrease deformation magnitude
              to remove self-intersections in FFD box ---*/
              if (nNegativeDeterminants > 0) {
                if (rank == MASTER_NODE) {
                  cout << "Self-intersections within FFD box present. ";
                  cout << "Performing iterative deformation reduction procedure." << endl;
                }

                /*--- Lower the deformation magnitude and add this to the total deformation value in config ---*/
                for (iDV = 0; iDV < config->GetnDV(); iDV++) {
                  for (auto iDVValue = 0u; iDVValue < config->GetnDVValue(iDV); iDVValue++) {
                    auto dvValue = config->GetDVValue(iDV, iDVValue);
                    config->SetDVValue(iDV, iDVValue, -dvValue / 2);
                    totaldeformation[iDV][iDVValue] -= dvValue / 2;
                  }
                }

                deformationDifference /= 2.0;
                deformationFactor -= deformationDifference;
                nNegativeDeterminantsPrevious = nNegativeDeterminants;

                /*--- Recursively check for self-intersections. ---*/
                unsigned short ffdIntPrevIter, ffdIntPrevDepth = 0;

                for (ffdIntPrevIter = 1; ffdIntPrevIter <= ffdIntPrevMaxIter; ffdIntPrevIter++) {
                  if (rank == MASTER_NODE) cout << "Checking FFD box intersections with the solid surfaces." << endl;
                  CheckFFDIntersections(geometry, config, ffdBox[iFFDBox], iFFDBox);

                  /*--- Compute the parametric coordinates of the child box
                  control points (using the parent FFDBox)  ---*/
                  for (iChild = 0; iChild < ffdBox[iFFDBox]->GetnChildFFDBox(); iChild++) {
                    ffdBoxTag = ffdBox[iFFDBox]->GetChildFFDBoxTag(iChild);
                    for (jFFDBox = 0; jFFDBox < GetnFFDBox(); jFFDBox++)
                      if (ffdBoxTag == ffdBox[jFFDBox]->GetTag()) break;
                    SetParametricCoordCP(geometry, config, ffdBox[iFFDBox], ffdBox[jFFDBox]);
                  }

                  /*--- Update the parametric coordinates if it is a child FFDBox ---*/
                  iLevel = ffdBox[iFFDBox]->GetLevel();
                  if (iLevel > 0) UpdateParametricCoord(geometry, config, ffdBox[iFFDBox], iFFDBox);

                  /*--- Apply the design variables to the control point position ---*/
                  ApplyDesignVariables(geometry, config, ffdBox, iFFDBox);

                  /*--- Recompute cartesian coordinates using the new control point location ---*/
                  maxDiff = SetCartesianCoord(geometry, config, ffdBox[iFFDBox], iFFDBox, false);

                  /*--- Check for self-intersections in FFD box ---*/
                  nNegativeDeterminants = CalculateJacobianDeterminant(geometry, config, ffdBox[iFFDBox]);

                  if (rank == MASTER_NODE) {
                    cout << "Amount of points with negative Jacobian determinant for iteration ";
                    cout << ffdIntPrevIter << ": " << nNegativeDeterminants << endl;
                    cout << "Remaining amount of original deformation: " << deformationFactor * 100.0 << " percent."
                         << endl;
                  }

                  /*--- Recursively change deformation magnitude.
                  Increase if there are no points with negative determinants, decrease otherwise. ---*/
                  if (nNegativeDeterminants == 0) {
                    deformationDifference = abs(deformationDifference / 2.0);

                    /*--- Update recursion depth if there are no points with negative determinant.
                    Quit if maximum depth is reached. ---*/
                    ffdIntPrevDepth++;

                    if (ffdIntPrevDepth == ffdIntPrevMaxDepth) {
                      if (rank == MASTER_NODE) {
                        cout << "Maximum recursion depth reached." << endl;
                        cout << "Remaining amount of original deformation: " << endl;
                        cout << deformationFactor * 100.0 << " percent." << endl;
                      }
                      break;
                    }
                  } else {
                    deformationDifference = -abs(deformationDifference / 2.0);
                  }

                  if (ffdIntPrevIter < ffdIntPrevMaxIter) {
                    deformationFactor += deformationDifference;
                  }

                  /*--- Set DV values for next iteration. Always decrease absolute value,
                  since starting point of iteration is previously deformed value. ---*/
                  if (ffdIntPrevIter < ffdIntPrevMaxIter) {
                    su2double sign = -1.0;
                    if ((nNegativeDeterminantsPrevious > 0 && nNegativeDeterminants > 0) ||
                        (nNegativeDeterminantsPrevious == 0 && nNegativeDeterminants == 0)) {
                      sign = 1.0;
                    }
                    for (iDV = 0; iDV < config->GetnDV(); iDV++) {
                      for (auto iDVValue = 0u; iDVValue < config->GetnDVValue(iDV); iDVValue++) {
                        auto dvValue = sign * config->GetDVValue(iDV, iDVValue);
                        config->SetDVValue(iDV, iDVValue, dvValue / 2.0);
                        totaldeformation[iDV][iDVValue] += dvValue / 2.0;
                      }
                    }
                  }
                  nNegativeDeterminantsPrevious = nNegativeDeterminants;
                }
              }

            }  // end SU2_DEF

            /*--- Reparametrization of the parent FFD box ---*/

            for (iParent = 0; iParent < ffdBox[iFFDBox]->GetnParentFFDBox(); iParent++) {
              ffdBoxTag = ffdBox[iFFDBox]->GetParentFFDBoxTag(iParent);
              for (jFFDBox = 0; jFFDBox < GetnFFDBox(); jFFDBox++)
                if (ffdBoxTag == ffdBox[jFFDBox]->GetTag()) break;
              UpdateParametricCoord(geometry, config, ffdBox[jFFDBox], jFFDBox);
            }

            /*--- Compute the new location of the control points of the child boxes
             (using the parent FFDBox) ---*/

            for (iChild = 0; iChild < ffdBox[iFFDBox]->GetnChildFFDBox(); iChild++) {
              ffdBoxTag = ffdBox[iFFDBox]->GetChildFFDBoxTag(iChild);
              for (jFFDBox = 0; jFFDBox < GetnFFDBox(); jFFDBox++)
                if (ffdBoxTag == ffdBox[jFFDBox]->GetTag()) break;
              GetCartesianCoordCP(geometry, config, ffdBox[iFFDBox], ffdBox[jFFDBox]);
            }
          }
        }

        /*--- If polar, compute the cartesians coordinates ---*/

        if (cylindrical) {
          for (iFFDBox = 0; iFFDBox < GetnFFDBox(); iFFDBox++) {
            ffdBox[iFFDBox]->SetCyl2CartCornerPoints(config);
            ffdBox[iFFDBox]->SetCyl2CartControlPoints(config);
          }
        } else if (spherical || polar) {
          for (iFFDBox = 0; iFFDBox < GetnFFDBox(); iFFDBox++) {
            ffdBox[iFFDBox]->SetSphe2CartCornerPoints(config);
            ffdBox[iFFDBox]->SetSphe2CartControlPoints(config);
          }
        }

        /*--- Output the deformed FFD Boxes ---*/

        if ((rank == MASTER_NODE) && (config->GetKindSU2() != Su2Component::SU2_DOT)) {
          for (unsigned short iFile = 0; iFile < config->GetnVolumeOutputFiles(); iFile++) {
            auto fileFormat = config->GetVolumeOutputFiles();

            if (IsParaview(fileFormat[iFile])) {
              cout << "Writing a Paraview file of the FFD boxes." << endl;
              for (iFFDBox = 0; iFFDBox < GetnFFDBox(); iFFDBox++) {
                ffdBox[iFFDBox]->SetParaview(geometry, iFFDBox, false);
              }
            } else if (IsTecplot(fileFormat[iFile])) {
              cout << "Writing a Tecplot file of the FFD boxes." << endl;
              for (iFFDBox = 0; iFFDBox < GetnFFDBox(); iFFDBox++) {
                ffdBox[iFFDBox]->SetTecplot(geometry, iFFDBox, false);
              }
            } else if (fileFormat[iFile] == OutputType::CGNS) {
              cout << "Writing a CGNS file of the FFD boxes." << endl;
              for (iFFDBox = 0; iFFDBox < GetnFFDBox(); iFFDBox++) {
                ffdBox[iFFDBox]->SetCGNS(geometry, iFFDBox, false);
              }
            }
          }
        }
      }
    }

    else {
      SU2_MPI::Error("There are no FFD Boxes in the mesh file!!", CURRENT_FUNCTION);
    }

  }

  /*--- External surface file based ---*/

  else if (config->GetDesignVariable(0) == SURFACE_FILE) {
    /*--- Check whether a surface file exists for input ---*/
    ofstream surfaceFile;
    string filename = config->GetDVFilename();
    surfaceFile.open(filename.c_str(), ios::in);

    /*--- A surface file does not exist, so write a new one for the
     markers that are specified as part of the motion. ---*/
    if (surfaceFile.fail()) {
      if (rank == MASTER_NODE && size == SINGLE_NODE) {
        cout << "No surface positions file found. Writing a template file: " << filename << "." << endl;

        surfaceFile.open(filename.c_str(), ios::out);
        surfaceFile.precision(15);
        unsigned long iMarker, jPoint, globalIndex, iVertex;
        su2double* coords;
        for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
          if (config->GetMarkerAllDV(iMarker) == YES) {
            for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
              jPoint = geometry->vertex[iMarker][iVertex]->GetNode();
              globalIndex = geometry->nodes->GetGlobalIndex(jPoint);
              coords = geometry->nodes->GetCoord(jPoint);
              surfaceFile << globalIndex << "\t" << coords[0] << "\t" << coords[1];
              if (geometry->GetnDim() == 2)
                surfaceFile << endl;
              else
                surfaceFile << "\t" << coords[2] << endl;
            }
          }
        }
        surfaceFile.close();

      } else {
        SU2_MPI::Error(
            "No surface positions file found and template writing not yet supported in parallel.\n To generate a "
            "template surface positions file, run SU2_DEF again in serial.",
            CURRENT_FUNCTION);
      }
    }

    else {
      /*--- A surface file exists, so read in the coordinates ---*/
      surfaceFile.close();
      if (rank == MASTER_NODE) cout << "Updating the surface coordinates from the input file." << endl;
      SetExternalDeformation(geometry, config, ZONE_0, 0);
    }

  }

  else if ((config->GetDesignVariable(0) == ROTATION) || (config->GetDesignVariable(0) == TRANSLATION) ||
           (config->GetDesignVariable(0) == SCALE) || (config->GetDesignVariable(0) == HICKS_HENNE) ||
           (config->GetDesignVariable(0) == SURFACE_BUMP) || (config->GetDesignVariable(0) == ANGLE_OF_ATTACK) ||
           (config->GetDesignVariable(0) == CST) || (config->GetDesignVariable(0) == HICKS_HENNE_CAMBER)) {
    /*--- Apply rotation, displacement and stretching design variables (this
     should be done before the bump function design variables) ---*/

    for (iDV = 0; iDV < config->GetnDV(); iDV++) {
      switch (config->GetDesignVariable(iDV)) {
        case SCALE:
          SetScale(geometry, config, iDV, false);
          break;
        case TRANSLATION:
          SetTranslation(geometry, config, iDV, false);
          break;
        case ROTATION:
          SetRotation(geometry, config, iDV, false);
          break;
      }
    }

    /*--- Apply the design variables to the control point position ---*/

    for (iDV = 0; iDV < config->GetnDV(); iDV++) {
      switch (config->GetDesignVariable(iDV)) {
        case HICKS_HENNE:
          SetHicksHenne(geometry, config, iDV, false);
          break;
      }
    }

    /*--- Apply the design variables to the control point position ---*/

    for (iDV = 0; iDV < config->GetnDV(); iDV++) {
      if (config->GetDesignVariable(iDV) == CST) {
        SetCST(geometry, config, iDV, false);
      }
    }

    /*--- Apply the design variables to the control point position ---*/

    for (iDV = 0; iDV < config->GetnDV(); iDV++) {
      switch (config->GetDesignVariable(iDV)) {
        case SURFACE_BUMP:
          SetSurfaceBump(geometry, config, iDV, false);
          break;
      }
    }

    /*--- Apply the angle of attack design variable ---*/

    for (iDV = 0; iDV < config->GetnDV(); iDV++) {
      switch (config->GetDesignVariable(iDV)) {
        case ANGLE_OF_ATTACK:
          SetAngleOfAttack(geometry, config, iDV, false);
          break;
      }
    }

    /*--- HICKS_HENNE_CAMBER design variable ---*/

    if (config->GetDesignVariable(0) == HICKS_HENNE_CAMBER) {
      SetHicksHenneCamber(geometry, config);
    }
  }

  /*--- NACA_4Digits design variable ---*/

  else if (config->GetDesignVariable(0) == NACA_4DIGITS) {
    SetNACA4Digits(geometry, config);
  }

  /*--- Parabolic airfoil design variable ---*/

  else if (config->GetDesignVariable(0) == PARABOLIC) {
    SetParabolic(geometry, config);
  }

  /*--- Airfoil from file design variable ---*/

  else if (config->GetDesignVariable(0) == AIRFOIL) {
    SetAirfoil(geometry, config);
  }

  /*--- FFD setting ---*/

  else if (config->GetDesignVariable(0) == FFD_SETTING) {
    if (rank == MASTER_NODE) cout << "No surface deformation (setting FFD)." << endl;
  }

  /*--- Scale, Translate, and Rotate will be done with rigid mesh transforms. ---*/

  else if ((config->GetDesignVariable(0) == ROTATION) || (config->GetDesignVariable(0) == TRANSLATION) ||
           (config->GetDesignVariable(0) == SCALE)) {
    /*--- If all markers are deforming, use volume method.
     If only some are deforming, use surface method ---*/

    /*--- iDV was uninitialized, so hard-coding to one. Check intended
     behavior (might want to loop over all iDV in case we have trans & rotate. ---*/
    iDV = 0;
    allmoving = true;

    /*--- Loop over markers ---*/
    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if (config->GetMarkerAllDV(iMarker) == NO) allmoving = false;
    }

    if (!allmoving) {
      /*---Only some markers are moving, use the surface method ---*/
      if (config->GetDesignVariable(0) == ROTATION) SetRotation(geometry, config, iDV, false);
      if (config->GetDesignVariable(0) == SCALE) SetScale(geometry, config, iDV, false);
      if (config->GetDesignVariable(0) == TRANSLATION) SetTranslation(geometry, config, iDV, false);
    } else {
      if (rank == MASTER_NODE) cout << "No surface deformation (scaling, rotation, or translation)." << endl;
    }
  }

  /*--- Design variable not implement ---*/

  else {
    if (rank == MASTER_NODE) cout << "Design Variable not implemented yet" << endl;
  }

  return totaldeformation;
}

void CSurfaceMovement::SetSurfaceDerivative(CGeometry* geometry, CConfig* config) {
  su2double dvValue = 0.0;

  unsigned short iDV = 0, iDVValue = 0;

  for (iDV = 0; iDV < config->GetnDV(); iDV++) {
    for (iDVValue = 0; iDVValue < config->GetnDVValue(iDV); iDVValue++) {
      dvValue = config->GetDVValue(iDV, iDVValue);

      /*--- If value of the design variable is not 0.0 we apply the differentation.
       *     Note if multiple variables are non-zero, we end up with the sum of all the derivatives. ---*/

      if (dvValue != 0.0) {
        dvValue = 0.0;

        SU2_TYPE::SetDerivative(dvValue, 1.0);

        config->SetDVValue(iDV, iDVValue, dvValue);
      }
    }
  }

  /*--- Run the surface deformation with dvValue = 0.0 (no deformation at all) ---*/

  SetSurfaceDeformation(geometry, config);
}

void CSurfaceMovement::CopyBoundary(CGeometry* geometry, CConfig* config) {
  unsigned short iMarker;
  unsigned long iVertex, iPoint;
  su2double* coord;

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
      iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
      coord = geometry->nodes->GetCoord(iPoint);
      geometry->vertex[iMarker][iVertex]->SetCoord(coord);
    }
  }
}

void CSurfaceMovement::SetParametricCoord(CGeometry* geometry, CConfig* config, CFreeFormDefBox* valFfdBox,
                                          unsigned short iFFDBox) {
  const auto nDim = geometry->GetnDim();
  const bool cartesian = (config->GetFFDCoordSystem() == CARTESIAN);
  const bool cylindrical = (config->GetFFDCoordSystem() == CYLINDRICAL);
  const bool spherical = (config->GetFFDCoordSystem() == SPHERICAL);
  const bool polar = (config->GetFFDCoordSystem() == POLAR);

  /*--- Change order and control points reduce the complexity of the point inversion
   (this only works with boxes, in case of Bezier curves, and we maintain an internal copy). ---*/

  const bool boxFFD = true;
  if (boxFFD && (config->GetFFDBlending() == BEZIER)) {
    for (int iOrder = 0; iOrder < 2; iOrder++) {
      for (int jOrder = 0; jOrder < 2; jOrder++) {
        for (int kOrder = 0; kOrder < 2; kOrder++) {
          unsigned short lOrder = 0;
          unsigned short mOrder = 0;
          unsigned short nOrder = 0;
          if (iOrder == 1) {
            lOrder = valFfdBox->GetlOrder() - 1;
          }
          if (jOrder == 1) {
            mOrder = valFfdBox->GetmOrder() - 1;
          }
          if (kOrder == 1) {
            nOrder = valFfdBox->GetnOrder() - 1;
          }
          const auto* coord = valFfdBox->GetCoordControlPoints(lOrder, mOrder, nOrder);

          valFfdBox->SetCoordControlPoints(coord, iOrder, jOrder, kOrder);
        }
      }
    }

    valFfdBox->SetlOrder(2);
    valFfdBox->SetmOrder(2);
    valFfdBox->SetnOrder(2);
    valFfdBox->SetnControlPoints();
    valFfdBox->blendingFunction[0]->SetOrder(2, 2);
    valFfdBox->blendingFunction[1]->SetOrder(2, 2);
    valFfdBox->blendingFunction[2]->SetOrder(2, 2);
  }

  /*--- Point inversion algorithm with a basic box ---*/

  su2double myMaxDiff = 0.0;
  unsigned long totalVertex = 0;
  unsigned long visitedVertex = 0;
  unsigned long mappedVertex = 0;
  su2double paramCoordGuess[3] = {0.5, 0.5, 0.5};

  /*--- Check that the box is defined correctly for the preliminary point containment check,
   * by checking that the midpoint of the box is considered to be inside it. ---*/

  su2double boxMidPoint[3] = {};
  for (int iOrder = 0; iOrder < 2; iOrder++) {
    for (int jOrder = 0; jOrder < 2; jOrder++) {
      for (int kOrder = 0; kOrder < 2; kOrder++) {
        const auto* coord = valFfdBox->GetCoordControlPoints(iOrder, jOrder, kOrder);
        boxMidPoint[0] += 0.125 * coord[0];
        boxMidPoint[1] += 0.125 * coord[1];
        boxMidPoint[2] += 0.125 * coord[2];
      }
    }
  }
  if (!valFfdBox->CheckPointInsideFFD(boxMidPoint)) {
    SU2_MPI::Error("The FFD box '" + valFfdBox->GetTag() +
                       "' is not properly defined. The first 4 points must be listed counter\n"
                       "clockwise, such that applying the right-hand rule results in a vector into the box.\n"
                       "This is according to the VTK hexahedron ordering:\n"
                       "    7 +----+ 6 \n"
                       "     /|   /|   \n"
                       "  4 +----+5|   \n"
                       "    |3+--|-+ 2 \n"
                       "    |/   |/    \n"
                       "  0 +----+ 1   \n"
                       "The CCW convention also applies in 2D, where only the bottom face is specified.",
                   CURRENT_FUNCTION);
  }

  for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllDV(iMarker) == YES) {
      totalVertex += geometry->nVertex[iMarker];

      for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        /*--- Get the cartesian coordinates ---*/

        su2double cartCoord[3] = {};
        for (auto iDim = 0u; iDim < nDim; iDim++) cartCoord[iDim] = geometry->vertex[iMarker][iVertex]->GetCoord(iDim);

        /*--- Transform the cartesian into polar ---*/

        if (!cartesian) {
          const su2double x0 = config->GetFFDAxis(0);
          const su2double y0 = config->GetFFDAxis(1);
          const su2double z0 = config->GetFFDAxis(2);

          const su2double xbar = cartCoord[0] - x0;
          const su2double ybar = cartCoord[1] - y0;
          const su2double zbar = cartCoord[2] - z0;

          cartCoord[1] = atan2(zbar, ybar);
          if (cartCoord[1] > PI_NUMBER / 2.0) cartCoord[1] -= 2.0 * PI_NUMBER;

          if (cylindrical) {
            cartCoord[0] = sqrt(ybar * ybar + zbar * zbar);
            cartCoord[2] = xbar;
          } else if (spherical || polar) {
            cartCoord[0] = sqrt(xbar * xbar + ybar * ybar + zbar * zbar);
            cartCoord[2] = acos(xbar / cartCoord[0]);
          }
        }

        const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        /*--- If the point is inside the FFD, compute the value of the parametric coordinate. ---*/

        if (valFfdBox->CheckPointInsideFFD(cartCoord)) {
          /*--- Find the parametric coordinate ---*/

          ++visitedVertex;
          auto* paramCoord = valFfdBox->GetParametricCoordIterative(iPoint, cartCoord, paramCoordGuess, config);

          /*--- Compute the cartesian coordinates using the parametric coordinates
           to check that everything is correct ---*/

          const auto* cartCoordNew = valFfdBox->EvalCartesianCoord(paramCoord);

          /*--- Compute max difference between original value and the recomputed value ---*/

          const su2double diff = GeometryToolbox::Distance(nDim, cartCoordNew, cartCoord);
          myMaxDiff = max(myMaxDiff, diff);

          /*--- If the parametric coordinates are in (-tol, 1+tol) the point belongs to the valFfdBox ---*/

          if (((paramCoord[0] >= -config->GetFFDTol()) && (paramCoord[0] <= 1.0 + config->GetFFDTol())) &&
              ((paramCoord[1] >= -config->GetFFDTol()) && (paramCoord[1] <= 1.0 + config->GetFFDTol())) &&
              ((paramCoord[2] >= -config->GetFFDTol()) && (paramCoord[2] <= 1.0 + config->GetFFDTol()))) {
            /*--- Rectification of the initial tolerance (we have detected situations
             where 0.0 and 1.0 do not work properly. ---*/

            const su2double lowerLimit = config->GetFFDTol();
            const su2double upperLimit = 1.0 - config->GetFFDTol();

            paramCoord[0] = fmin(fmax(lowerLimit, paramCoord[0]), upperLimit);
            paramCoord[1] = fmin(fmax(lowerLimit, paramCoord[1]), upperLimit);
            paramCoord[2] = fmin(fmax(lowerLimit, paramCoord[2]), upperLimit);

            /*--- Set the value of the parametric coordinate ---*/

            ++mappedVertex;
            valFfdBox->SetMarkerIndex(iMarker);
            valFfdBox->SetVertexIndex(iVertex);
            valFfdBox->SetPointIndex(iPoint);
            valFfdBox->SetParametricCoord(paramCoord);
            valFfdBox->SetCartesianCoord(cartCoord);

            paramCoordGuess[0] = paramCoord[0];
            paramCoordGuess[1] = paramCoord[1];
            paramCoordGuess[2] = paramCoord[2];
          }

          if (diff >= config->GetFFDTol()) {
            cout << "Please check this point: Local (" << paramCoord[0] << " " << paramCoord[1] << " " << paramCoord[2]
                 << ") <-> Global (" << cartCoord[0] << " " << cartCoord[1] << " " << cartCoord[2] << ") <-> Error "
                 << diff << " vs " << config->GetFFDTol() << "." << endl;
          }
        }
      }
    }
  }

  su2double maxDiff = 0.0;
  SU2_MPI::Reduce(&myMaxDiff, &maxDiff, 1, MPI_DOUBLE, MPI_MAX, MASTER_NODE, SU2_MPI::GetComm());

  unsigned long globalVertex = 0, globalVisited = 0, globalMapped = 0;
  SU2_MPI::Reduce(&totalVertex, &globalVertex, 1, MPI_UNSIGNED_LONG, MPI_SUM, MASTER_NODE, SU2_MPI::GetComm());
  SU2_MPI::Reduce(&visitedVertex, &globalVisited, 1, MPI_UNSIGNED_LONG, MPI_SUM, MASTER_NODE, SU2_MPI::GetComm());
  SU2_MPI::Reduce(&mappedVertex, &globalMapped, 1, MPI_UNSIGNED_LONG, MPI_SUM, MASTER_NODE, SU2_MPI::GetComm());

  if (rank == MASTER_NODE) {
    cout << "Computed parametric coord for FFD box '" << valFfdBox->GetTag() << "'\n";
    cout << "  Number of vertices (Total, Inside FFD, Mapped to FFD): " << globalVertex;
    cout << ", " << globalVisited << ", " << globalMapped << "\n";
    cout << "  Max coord difference: " << maxDiff << "\n";
  }

  /*--- After the point inversion, copy the original information back. ---*/

  if (boxFFD) {
    valFfdBox->SetOriginalControlPoints();
    if (config->GetFFDBlending() == BEZIER) {
      valFfdBox->blendingFunction[0]->SetOrder(valFfdBox->GetlOrder(), valFfdBox->GetlOrder());
      valFfdBox->blendingFunction[1]->SetOrder(valFfdBox->GetmOrder(), valFfdBox->GetmOrder());
      valFfdBox->blendingFunction[2]->SetOrder(valFfdBox->GetnOrder(), valFfdBox->GetnOrder());
    }
  }
}

void CSurfaceMovement::SetParametricCoordCP(CGeometry* geometry, CConfig* config, CFreeFormDefBox* ffdBoxParent,
                                            CFreeFormDefBox* ffdBoxChild) {
  unsigned short iOrder, jOrder, kOrder;
  su2double *cartCoord, *paramCoord, paramCoordGuess[3];

  for (iOrder = 0; iOrder < ffdBoxChild->GetlOrder(); iOrder++)
    for (jOrder = 0; jOrder < ffdBoxChild->GetmOrder(); jOrder++)
      for (kOrder = 0; kOrder < ffdBoxChild->GetnOrder(); kOrder++) {
        cartCoord = ffdBoxChild->GetCoordControlPoints(iOrder, jOrder, kOrder);
        paramCoord = ffdBoxParent->GetParametricCoordIterative(0, cartCoord, paramCoordGuess, config);
        ffdBoxChild->SetParCoordControlPoints(paramCoord, iOrder, jOrder, kOrder);
      }

  if (rank == MASTER_NODE)
    cout << "Compute parametric coord (CP) | FFD parent box: " << ffdBoxParent->GetTag()
         << ". FFD child box: " << ffdBoxChild->GetTag() << "." << endl;
}

void CSurfaceMovement::GetCartesianCoordCP(CGeometry* geometry, CConfig* config, CFreeFormDefBox* ffdBoxParent,
                                           CFreeFormDefBox* ffdBoxChild) {
  unsigned short iOrder, jOrder, kOrder, iDim;
  su2double *cartCoord, *paramCoord;

  for (iOrder = 0; iOrder < ffdBoxChild->GetlOrder(); iOrder++)
    for (jOrder = 0; jOrder < ffdBoxChild->GetmOrder(); jOrder++)
      for (kOrder = 0; kOrder < ffdBoxChild->GetnOrder(); kOrder++) {
        paramCoord = ffdBoxChild->GetParCoordControlPoints(iOrder, jOrder, kOrder);

        /*--- Clip the value of the parametric coordinates (just in case)  ---*/
        for (iDim = 0; iDim < 3; iDim++) {
          if (paramCoord[iDim] >= 1.0) paramCoord[iDim] = 1.0;
          if (paramCoord[iDim] <= 0.0) paramCoord[iDim] = 0.0;
        }

        cartCoord = ffdBoxParent->EvalCartesianCoord(paramCoord);
        ffdBoxChild->SetCoordControlPoints(cartCoord, iOrder, jOrder, kOrder);
        ffdBoxChild->SetCoordControlPointsCopy(cartCoord, iOrder, jOrder, kOrder);
      }

  if (rank == MASTER_NODE)
    cout << "Update cartesian coord (CP)   | FFD parent box: " << ffdBoxParent->GetTag()
         << ". FFD child box: " << ffdBoxChild->GetTag() << "." << endl;
}

void CSurfaceMovement::CheckFFDDimension(CGeometry* geometry, CConfig* config, CFreeFormDefBox* valFfdBox,
                                         unsigned short iFFDBox) {
  unsigned short iIndex, jIndex, kIndex, lDegree, mDegree, nDegree, iDV;
  bool outOffLimits;
  bool polar = (config->GetFFDCoordSystem() == POLAR);

  lDegree = valFfdBox->GetlOrder() - 1;
  mDegree = valFfdBox->GetmOrder() - 1;
  nDegree = valFfdBox->GetnOrder() - 1;

  outOffLimits = false;
  for (iDV = 0; iDV < config->GetnDV(); iDV++) {
    if (config->GetFFDTag(iDV) == valFfdBox->GetTag()) {
      switch (config->GetDesignVariable(iDV)) {
        case FFD_CONTROL_POINT_2D:
          if (polar) {
            iIndex = SU2_TYPE::Int(fabs(config->GetParamDV(iDV, 1)));
            kIndex = SU2_TYPE::Int(fabs(config->GetParamDV(iDV, 2)));
            if ((iIndex > lDegree) || (kIndex > nDegree)) outOffLimits = true;
          } else {
            iIndex = SU2_TYPE::Int(fabs(config->GetParamDV(iDV, 1)));
            jIndex = SU2_TYPE::Int(fabs(config->GetParamDV(iDV, 2)));
            if ((iIndex > lDegree) || (jIndex > mDegree)) outOffLimits = true;
          }
          break;
        case FFD_CAMBER:
        case FFD_THICKNESS:
          iIndex = SU2_TYPE::Int(fabs(config->GetParamDV(iDV, 1)));
          jIndex = SU2_TYPE::Int(fabs(config->GetParamDV(iDV, 2)));
          if ((iIndex > lDegree) || (jIndex > mDegree)) outOffLimits = true;
          break;
        case FFD_CAMBER_2D:
        case FFD_THICKNESS_2D:
          iIndex = SU2_TYPE::Int(fabs(config->GetParamDV(iDV, 1)));
          if (iIndex > lDegree) outOffLimits = true;
          break;
        case FFD_CONTROL_POINT:
        case FFD_NACELLE:
          iIndex = SU2_TYPE::Int(fabs(config->GetParamDV(iDV, 1)));
          jIndex = SU2_TYPE::Int(fabs(config->GetParamDV(iDV, 2)));
          kIndex = SU2_TYPE::Int(fabs(config->GetParamDV(iDV, 3)));
          if ((iIndex > lDegree) || (jIndex > mDegree) || (kIndex > nDegree)) outOffLimits = true;
          break;
        case FFD_GULL:
        case FFD_TWIST:
          jIndex = SU2_TYPE::Int(fabs(config->GetParamDV(iDV, 1)));
          if (jIndex > mDegree) outOffLimits = true;
          break;
      }
    }
  }

  if (rank == MASTER_NODE) {
    if (outOffLimits) {
      char buf1[100], buf2[100];
      SPRINTF(buf1, "Design variables out off FFD limits (%u, %u, %u).\n", lDegree, mDegree, nDegree);
      SPRINTF(buf2, "Please check the ijk indices of the design variables.");
      SU2_MPI::Error(string(buf1) + string(buf2), CURRENT_FUNCTION);
    }
  }

  /*--- This barrier is important to guaranty that we will stop the software in a clean way ---*/

#ifdef HAVE_MPI
  SU2_MPI::Barrier(SU2_MPI::GetComm());
#endif
}

void CSurfaceMovement::CheckFFDIntersections(CGeometry* geometry, CConfig* config, CFreeFormDefBox* valFfdBox,
                                             unsigned short iFFDBox) {
  su2double coord0[] = {0, 0, 0}, coord1[] = {0, 0, 0};
  unsigned short index, iMarker, iNode, jNode, lDegree, mDegree, nDegree, iDim;
  unsigned long iElem, iPoint, jPoint;
  bool iPlaneIntersectA = false, iPlaneIntersectB = false;
  bool jPlaneIntersectA = false, jPlaneIntersectB = false;
  bool kPlaneIntersectA = false, kPlaneIntersectB = false;
  su2double x0, y0, z0, xbar, ybar, zbar;

  Su2Component kindSU2 = config->GetKindSU2();
  bool ffdSymmetryPlane = config->GetFFDSymmetryPlane();
  bool cylindrical = (config->GetFFDCoordSystem() == CYLINDRICAL);
  bool spherical = (config->GetFFDCoordSystem() == SPHERICAL);
  bool polar = (config->GetFFDCoordSystem() == POLAR);
  bool cartesian = (config->GetFFDCoordSystem() == CARTESIAN);

  lDegree = valFfdBox->GetlOrder() - 1;
  mDegree = valFfdBox->GetmOrder() - 1;
  nDegree = valFfdBox->GetnOrder() - 1;

  if (config->GetFFDContinuity() != USER_INPUT) {
    /*--- Check intersection with plane i=0 ---*/

    su2double* iPlaneCoord0A = valFfdBox->GetCoordControlPoints(0, 0, 0);
    su2double* iPlaneCoord1A = valFfdBox->GetCoordControlPoints(0, 0, nDegree);
    su2double* iPlaneCoord2A = valFfdBox->GetCoordControlPoints(0, mDegree, 0);

    su2double* iPlaneCoord0A2 = valFfdBox->GetCoordControlPoints(0, mDegree, nDegree);
    su2double* iPlaneCoord1A2 = valFfdBox->GetCoordControlPoints(0, mDegree, 0);
    su2double* iPlaneCoord2A2 = valFfdBox->GetCoordControlPoints(0, 0, nDegree);

    /*--- Check intersection with plane i=lDegree ---*/

    su2double* iPlaneCoord0B = valFfdBox->GetCoordControlPoints(lDegree, 0, 0);
    su2double* iPlaneCoord1B = valFfdBox->GetCoordControlPoints(lDegree, 0, nDegree);
    su2double* iPlaneCoord2B = valFfdBox->GetCoordControlPoints(lDegree, mDegree, 0);

    su2double* iPlaneCoord0B2 = valFfdBox->GetCoordControlPoints(lDegree, mDegree, nDegree);
    su2double* iPlaneCoord1B2 = valFfdBox->GetCoordControlPoints(lDegree, mDegree, 0);
    su2double* iPlaneCoord2B2 = valFfdBox->GetCoordControlPoints(lDegree, 0, nDegree);

    /*--- Check intersection with plane j=0 ---*/

    su2double* jPlaneCoord0A = valFfdBox->GetCoordControlPoints(0, 0, 0);
    su2double* jPlaneCoord1A = valFfdBox->GetCoordControlPoints(0, 0, nDegree);
    su2double* jPlaneCoord2A = valFfdBox->GetCoordControlPoints(lDegree, 0, 0);

    su2double* jPlaneCoord0A2 = valFfdBox->GetCoordControlPoints(lDegree, 0, nDegree);
    su2double* jPlaneCoord1A2 = valFfdBox->GetCoordControlPoints(lDegree, 0, 0);
    su2double* jPlaneCoord2A2 = valFfdBox->GetCoordControlPoints(0, 0, nDegree);

    /*--- Check intersection with plane j=mDegree ---*/

    su2double* jPlaneCoord0B = valFfdBox->GetCoordControlPoints(0, mDegree, 0);
    su2double* jPlaneCoord1B = valFfdBox->GetCoordControlPoints(0, mDegree, nDegree);
    su2double* jPlaneCoord2B = valFfdBox->GetCoordControlPoints(lDegree, mDegree, 0);

    su2double* jPlaneCoord0B2 = valFfdBox->GetCoordControlPoints(lDegree, mDegree, nDegree);
    su2double* jPlaneCoord1B2 = valFfdBox->GetCoordControlPoints(lDegree, mDegree, 0);
    su2double* jPlaneCoord2B2 = valFfdBox->GetCoordControlPoints(0, mDegree, nDegree);

    /*--- Check intersection with plane k=0 ---*/

    su2double* kPlaneCoord0A = valFfdBox->GetCoordControlPoints(0, 0, 0);
    su2double* kPlaneCoord1A = valFfdBox->GetCoordControlPoints(0, mDegree, 0);
    su2double* kPlaneCoord2A = valFfdBox->GetCoordControlPoints(lDegree, 0, 0);

    su2double* kPlaneCoord0A2 = valFfdBox->GetCoordControlPoints(lDegree, mDegree, 0);
    su2double* kPlaneCoord1A2 = valFfdBox->GetCoordControlPoints(lDegree, 0, 0);
    su2double* kPlaneCoord2A2 = valFfdBox->GetCoordControlPoints(0, mDegree, 0);

    /*--- Check intersection with plane k=nDegree ---*/

    su2double* kPlaneCoord0B = valFfdBox->GetCoordControlPoints(0, 0, nDegree);
    su2double* kPlaneCoord1B = valFfdBox->GetCoordControlPoints(0, mDegree, nDegree);
    su2double* kPlaneCoord2B = valFfdBox->GetCoordControlPoints(lDegree, 0, nDegree);

    su2double* kPlaneCoord0B2 = valFfdBox->GetCoordControlPoints(lDegree, mDegree, nDegree);
    su2double* kPlaneCoord1B2 = valFfdBox->GetCoordControlPoints(lDegree, 0, nDegree);
    su2double* kPlaneCoord2B2 = valFfdBox->GetCoordControlPoints(0, mDegree, nDegree);

    /*--- Loop over all the grid triangles ---*/

    iPlaneIntersectA = false;
    iPlaneIntersectB = false;
    jPlaneIntersectA = false;
    jPlaneIntersectB = false;
    kPlaneIntersectA = false;
    kPlaneIntersectB = false;

    /*--- Only the markers in the moving list ---*/

    for (iMarker = 0; iMarker < geometry->GetnMarker(); iMarker++) {
      if (((config->GetMarkerAllMoving(iMarker) == YES) && (kindSU2 == Su2Component::SU2_CFD)) ||
          ((config->GetMarkerAllDV(iMarker) == YES) && (kindSU2 == Su2Component::SU2_DEF)) ||
          ((config->GetMarkerAllDV(iMarker) == YES) && (kindSU2 == Su2Component::SU2_GEO)) ||
          ((config->GetMarkerAllDV(iMarker) == YES) && (kindSU2 == Su2Component::SU2_DOT)) ||
          ((config->GetMarkerAllDV(iMarker) == YES) && (config->GetDirectDiff() == D_DESIGN))) {
        for (iElem = 0; iElem < geometry->GetnElemBound(iMarker); iElem++) {
          for (iNode = 0; iNode < geometry->bound[iMarker][iElem]->GetnNodes(); iNode++) {
            iPoint = geometry->bound[iMarker][iElem]->GetNode(iNode);

            for (jNode = 0; jNode < geometry->bound[iMarker][iElem]->GetnNodes(); jNode++) {
              jPoint = geometry->bound[iMarker][iElem]->GetNode(jNode);

              if (jPoint > iPoint) {
                for (iDim = 0; iDim < geometry->GetnDim(); iDim++) {
                  coord0[iDim] = geometry->nodes->GetCoord(iPoint, iDim);
                  coord1[iDim] = geometry->nodes->GetCoord(jPoint, iDim);
                }

                /*--- Write the coordinates in the right parametric system ---*/

                if (cylindrical) {
                  x0 = config->GetFFDAxis(0);
                  y0 = config->GetFFDAxis(1);
                  z0 = config->GetFFDAxis(2);

                  xbar = coord0[0] - x0;
                  ybar = coord0[1] - y0;
                  zbar = coord0[2] - z0;

                  coord0[0] = sqrt(ybar * ybar + zbar * zbar);
                  coord0[1] = atan2(zbar, ybar);
                  if (coord0[1] > PI_NUMBER / 2.0) coord0[1] -= 2.0 * PI_NUMBER;
                  coord0[2] = xbar;

                  xbar = coord1[0] - x0;
                  ybar = coord1[1] - y0;
                  zbar = coord1[2] - z0;

                  coord1[0] = sqrt(ybar * ybar + zbar * zbar);
                  coord1[1] = atan2(zbar, ybar);
                  if (coord1[1] > PI_NUMBER / 2.0) coord1[1] -= 2.0 * PI_NUMBER;
                  coord1[2] = xbar;

                }

                else if (spherical || polar) {
                  x0 = config->GetFFDAxis(0);
                  y0 = config->GetFFDAxis(1);
                  z0 = config->GetFFDAxis(2);

                  xbar = coord0[0] - x0;
                  ybar = coord0[1] - y0;
                  zbar = coord0[2] - z0;

                  coord0[0] = sqrt(xbar * xbar + ybar * ybar + zbar * zbar);
                  coord0[1] = atan2(zbar, ybar);
                  if (coord0[1] > PI_NUMBER / 2.0) coord0[1] -= 2.0 * PI_NUMBER;
                  coord0[2] = acos(xbar / coord0[0]);

                  xbar = coord1[0] - x0;
                  ybar = coord1[1] - y0;
                  zbar = coord1[2] - z0;

                  coord1[0] = sqrt(xbar * xbar + ybar * ybar + zbar * zbar);
                  coord1[1] = atan2(zbar, ybar);
                  if (coord1[1] > PI_NUMBER / 2.0) coord1[1] -= 2.0 * PI_NUMBER;
                  coord1[2] = acos(xbar / coord1[0]);
                }

                if (geometry->GetnDim() == 3) {
                  if (!iPlaneIntersectA) {
                    if (geometry->SegmentIntersectsTriangle(coord0, coord1, iPlaneCoord0A, iPlaneCoord1A,
                                                            iPlaneCoord2A)) {
                      iPlaneIntersectA = true;
                    }
                    if (geometry->SegmentIntersectsTriangle(coord0, coord1, iPlaneCoord0A2, iPlaneCoord1A2,
                                                            iPlaneCoord2A2)) {
                      iPlaneIntersectA = true;
                    }
                  }

                  if (!iPlaneIntersectB) {
                    if (geometry->SegmentIntersectsTriangle(coord0, coord1, iPlaneCoord0B, iPlaneCoord1B,
                                                            iPlaneCoord2B)) {
                      iPlaneIntersectB = true;
                    }
                    if (geometry->SegmentIntersectsTriangle(coord0, coord1, iPlaneCoord0B2, iPlaneCoord1B2,
                                                            iPlaneCoord2B2)) {
                      iPlaneIntersectB = true;
                    }
                  }

                  if ((!jPlaneIntersectA) && (!ffdSymmetryPlane)) {
                    if (geometry->SegmentIntersectsTriangle(coord0, coord1, jPlaneCoord0A, jPlaneCoord1A,
                                                            jPlaneCoord2A)) {
                      jPlaneIntersectA = true;
                    }
                    if (geometry->SegmentIntersectsTriangle(coord0, coord1, jPlaneCoord0A2, jPlaneCoord1A2,
                                                            jPlaneCoord2A2)) {
                      jPlaneIntersectA = true;
                    }
                  }

                  if (cartesian) {
                    if ((!jPlaneIntersectB) && (!ffdSymmetryPlane)) {
                      if (geometry->SegmentIntersectsTriangle(coord0, coord1, jPlaneCoord0B, jPlaneCoord1B,
                                                              jPlaneCoord2B)) {
                        jPlaneIntersectB = true;
                      }
                      if (geometry->SegmentIntersectsTriangle(coord0, coord1, jPlaneCoord0B2, jPlaneCoord1B2,
                                                              jPlaneCoord2B2)) {
                        jPlaneIntersectB = true;
                      }
                    }
                  } else {
                    if (!jPlaneIntersectB) {
                      if (geometry->SegmentIntersectsTriangle(coord0, coord1, jPlaneCoord0B, jPlaneCoord1B,
                                                              jPlaneCoord2B)) {
                        jPlaneIntersectB = true;
                      }
                      if (geometry->SegmentIntersectsTriangle(coord0, coord1, jPlaneCoord0B2, jPlaneCoord1B2,
                                                              jPlaneCoord2B2)) {
                        jPlaneIntersectB = true;
                      }
                    }
                  }

                  if (!kPlaneIntersectA) {
                    if (geometry->SegmentIntersectsTriangle(coord0, coord1, kPlaneCoord0A, kPlaneCoord1A,
                                                            kPlaneCoord2A)) {
                      kPlaneIntersectA = true;
                    }
                    if (geometry->SegmentIntersectsTriangle(coord0, coord1, kPlaneCoord0A2, kPlaneCoord1A2,
                                                            kPlaneCoord2A2)) {
                      kPlaneIntersectA = true;
                    }
                  }

                  if (!kPlaneIntersectB) {
                    if (geometry->SegmentIntersectsTriangle(coord0, coord1, kPlaneCoord0B, kPlaneCoord1B,
                                                            kPlaneCoord2B)) {
                      kPlaneIntersectB = true;
                    }
                    if (geometry->SegmentIntersectsTriangle(coord0, coord1, kPlaneCoord0B2, kPlaneCoord1B2,
                                                            kPlaneCoord2B2)) {
                      kPlaneIntersectB = true;
                    }
                  }

                } else {
                  if (!iPlaneIntersectA) {
                    if (geometry->SegmentIntersectsLine(coord0, coord1, iPlaneCoord0A, iPlaneCoord2A)) {
                      iPlaneIntersectA = true;
                    }
                  }
                  if (!iPlaneIntersectB) {
                    if (geometry->SegmentIntersectsLine(coord0, coord1, iPlaneCoord0B, iPlaneCoord2B)) {
                      iPlaneIntersectB = true;
                    }
                  }
                  if (!jPlaneIntersectA) {
                    if (geometry->SegmentIntersectsLine(coord0, coord1, jPlaneCoord0A, jPlaneCoord2A)) {
                      jPlaneIntersectA = true;
                    }
                  }
                  if (!jPlaneIntersectB) {
                    if (geometry->SegmentIntersectsLine(coord0, coord1, jPlaneCoord0B, jPlaneCoord2B)) {
                      jPlaneIntersectB = true;
                    }
                  }
                }
              }
            }
          }
        }
      }
    }

    /*--- Comunicate the planes that interesect the surface ---*/

    unsigned short myCode[6] = {0, 0, 0, 0, 0, 0}, code[6] = {0, 0, 0, 0, 0, 0};

    if (iPlaneIntersectA) myCode[0] = 1;
    if (iPlaneIntersectB) myCode[1] = 1;
    if (jPlaneIntersectA) myCode[2] = 1;
    if (jPlaneIntersectB) myCode[3] = 1;
    if (kPlaneIntersectA) myCode[4] = 1;
    if (kPlaneIntersectB) myCode[5] = 1;

#ifdef HAVE_MPI

    /*--- Add SU2_MPI::Allreduce information using all the nodes ---*/

    SU2_MPI::Allreduce(&myCode, &code, 6, MPI_UNSIGNED_SHORT, MPI_SUM, SU2_MPI::GetComm());

#else

    code[0] = myCode[0];
    code[1] = myCode[1];
    code[2] = myCode[2];
    code[3] = myCode[3];
    code[4] = myCode[4];
    code[5] = myCode[5];

#endif

    iPlaneIntersectA = code[0] != 0;
    iPlaneIntersectB = code[1] != 0;
    jPlaneIntersectA = code[2] != 0;
    jPlaneIntersectB = code[3] != 0;
    kPlaneIntersectA = code[4] != 0;
    kPlaneIntersectB = code[5] != 0;

    /*--- Screen output ---*/

    if (rank == MASTER_NODE) {
      if (iPlaneIntersectA || iPlaneIntersectB || jPlaneIntersectA || jPlaneIntersectB || kPlaneIntersectA ||
          kPlaneIntersectB) {
        cout << "The FFD planes ";

        if (cartesian) {
          if (iPlaneIntersectA) cout << "i=0, ";
          if (iPlaneIntersectB) cout << "i=" << lDegree << ", ";
          if (jPlaneIntersectA) cout << "j=0, ";
          if (jPlaneIntersectB) cout << "j=" << mDegree << ", ";
          if (kPlaneIntersectA) cout << "k=0, ";
          if (kPlaneIntersectB) cout << "k=" << nDegree << ", ";
        } else if (cylindrical) {
          if (iPlaneIntersectA) cout << "r=0, ";
          if (iPlaneIntersectB) cout << "r=" << lDegree << ", ";
          if (jPlaneIntersectA) cout << "theta=0, ";
          if (jPlaneIntersectB) cout << "theta=" << mDegree << ", ";
          if (kPlaneIntersectA) cout << "z=0, ";
          if (kPlaneIntersectB) cout << "z=" << nDegree << ", ";
        } else if (spherical) {
          if (iPlaneIntersectA) cout << "r=0, ";
          if (iPlaneIntersectB) cout << "r=" << lDegree << ", ";
          if (jPlaneIntersectA) cout << "theta=0, ";
          if (jPlaneIntersectB) cout << "theta=" << mDegree << ", ";
          if (kPlaneIntersectA) cout << "phi=0, ";
          if (kPlaneIntersectB) cout << "phi=" << nDegree << ", ";
        } else if (polar) {
          if (iPlaneIntersectA) cout << "r=0, ";
          if (iPlaneIntersectB) cout << "r=" << lDegree << ", ";
          if (kPlaneIntersectA) cout << "theta=0, ";
          if (kPlaneIntersectB) cout << "theta=" << nDegree << ", ";
        }

        cout << "intersect solid surfaces." << endl;
      }
    }
  }

  /*--- Fix the FFD planes based on the intersections with solid surfaces,
   and the continuity level, check that we have enough degree for the continuity
   that we are looking for ---*/

  if (config->GetFFDContinuity() == USER_INPUT) {
    if (rank == MASTER_NODE) cout << "SU2 is fixing user's input planes." << endl;

    for (index = 0; index < config->GetnFFDFixIDir(); index++)
      if ((config->GetFFDFixIDir(index) <= lDegree) && (config->GetFFDFixIDir(index) >= 0))
        valFfdBox->SetFixIPlane(config->GetFFDFixIDir(index));
    for (index = 0; index < config->GetnFFDFixJDir(); index++)
      if ((config->GetFFDFixJDir(index) <= mDegree) && (config->GetFFDFixJDir(index) >= 0))
        valFfdBox->SetFixJPlane(config->GetFFDFixJDir(index));
    for (index = 0; index < config->GetnFFDFixKDir(); index++)
      if ((config->GetFFDFixKDir(index) <= nDegree) && (config->GetFFDFixKDir(index) >= 0))
        valFfdBox->SetFixKPlane(config->GetFFDFixKDir(index));
  }

  if (config->GetFFDContinuity() == DERIVATIVE_NONE) {
    if (rank == MASTER_NODE) cout << "SU2 is fixing the planes to maintain a continuous surface." << endl;

    if (iPlaneIntersectA) {
      valFfdBox->SetFixIPlane(0);
    }
    if (iPlaneIntersectB) {
      valFfdBox->SetFixIPlane(lDegree);
    }
    if (jPlaneIntersectA) {
      valFfdBox->SetFixJPlane(0);
    }
    if (jPlaneIntersectB) {
      valFfdBox->SetFixJPlane(mDegree);
    }
    if (kPlaneIntersectA) {
      valFfdBox->SetFixKPlane(0);
    }
    if (kPlaneIntersectB) {
      valFfdBox->SetFixKPlane(nDegree);
    }
  }

  if (config->GetFFDContinuity() == DERIVATIVE_1ST) {
    if (rank == MASTER_NODE) cout << "SU2 is fixing the planes to maintain a continuous 1st order derivative." << endl;

    if (iPlaneIntersectA) {
      valFfdBox->SetFixIPlane(0);
      valFfdBox->SetFixIPlane(1);
    }
    if (iPlaneIntersectB) {
      valFfdBox->SetFixIPlane(lDegree);
      valFfdBox->SetFixIPlane(lDegree - 1);
    }
    if (jPlaneIntersectA) {
      valFfdBox->SetFixJPlane(0);
      valFfdBox->SetFixJPlane(1);
    }
    if (jPlaneIntersectB) {
      valFfdBox->SetFixJPlane(mDegree);
      valFfdBox->SetFixJPlane(mDegree - 1);
    }
    if (kPlaneIntersectA) {
      valFfdBox->SetFixKPlane(0);
      valFfdBox->SetFixKPlane(1);
    }
    if (kPlaneIntersectB) {
      valFfdBox->SetFixKPlane(nDegree);
      valFfdBox->SetFixKPlane(nDegree - 1);
    }
  }

  if (config->GetFFDContinuity() == DERIVATIVE_2ND) {
    if (rank == MASTER_NODE) cout << "SU2 is fixing the planes to maintain a continuous 2nd order derivative." << endl;

    if ((iPlaneIntersectA) && (lDegree > 1)) {
      valFfdBox->SetFixIPlane(0);
      valFfdBox->SetFixIPlane(1);
      valFfdBox->SetFixIPlane(2);
    }
    if ((iPlaneIntersectB) && (lDegree > 1)) {
      valFfdBox->SetFixIPlane(lDegree);
      valFfdBox->SetFixIPlane(lDegree - 1);
      valFfdBox->SetFixIPlane(lDegree - 2);
    }
    if ((jPlaneIntersectA) && (mDegree > 1)) {
      valFfdBox->SetFixJPlane(0);
      valFfdBox->SetFixJPlane(1);
      valFfdBox->SetFixJPlane(2);
    }
    if ((jPlaneIntersectB) && (mDegree > 1)) {
      valFfdBox->SetFixJPlane(mDegree);
      valFfdBox->SetFixJPlane(mDegree - 1);
      valFfdBox->SetFixJPlane(mDegree - 2);
    }
    if ((kPlaneIntersectA) && (nDegree > 1)) {
      valFfdBox->SetFixKPlane(0);
      valFfdBox->SetFixKPlane(1);
      valFfdBox->SetFixKPlane(2);
    }
    if ((kPlaneIntersectB) && (nDegree > 1)) {
      valFfdBox->SetFixKPlane(nDegree);
      valFfdBox->SetFixKPlane(nDegree - 1);
      valFfdBox->SetFixKPlane(nDegree - 2);
    }
  }
}

void CSurfaceMovement::UpdateParametricCoord(CGeometry* geometry, CConfig* config, CFreeFormDefBox* valFfdBox,
                                             unsigned short iFFDBox) {
  unsigned short iMarker, iDim;
  unsigned long iVertex, iPoint, iSurfacePoints;
  su2double cartCoord[3] = {0.0, 0.0, 0.0}, *cartCoordNew, *cartCoordOld;
  su2double *paramCoord, *varCoord, paramCoordGuess[3] = {0.0, 0.0, 0.0};
  su2double maxDiff, myMaxDiff = 0.0, diff;

  /*--- Recompute the parametric coordinates ---*/

  for (iSurfacePoints = 0; iSurfacePoints < valFfdBox->GetnSurfacePoint(); iSurfacePoints++) {
    /*--- Get the marker of the surface point ---*/

    iMarker = valFfdBox->GetMarkerIndex(iSurfacePoints);

    if (config->GetMarkerAllDV(iMarker) == YES) {
      /*--- Get the vertex of the surface point ---*/

      iVertex = valFfdBox->GetVertexIndex(iSurfacePoints);
      iPoint = valFfdBox->GetPointIndex(iSurfacePoints);

      /*--- Get the parametric and cartesians coordinates of the
       surface point (they don't mach) ---*/

      paramCoord = valFfdBox->GetParametricCoord(iSurfacePoints);

      /*--- Compute and set the cartesian coord using the variation computed
       with the previous deformation ---*/

      varCoord = geometry->vertex[iMarker][iVertex]->GetVarCoord();
      cartCoordOld = geometry->nodes->GetCoord(iPoint);
      for (iDim = 0; iDim < 3; iDim++) cartCoord[iDim] = cartCoordOld[iDim] + varCoord[iDim];
      valFfdBox->SetCartesianCoord(cartCoord, iSurfacePoints);

      /*--- Find the parametric coordinate using as paramCoordGuess the previous value ---*/

      paramCoordGuess[0] = paramCoord[0];
      paramCoordGuess[1] = paramCoord[1];
      paramCoordGuess[2] = paramCoord[2];
      paramCoord = valFfdBox->GetParametricCoordIterative(iPoint, cartCoord, paramCoordGuess, config);

      /*--- Set the new value of the parametric coordinates ---*/

      valFfdBox->SetParametricCoord(paramCoord, iSurfacePoints);

      /*--- Compute the cartesian coordinates using the parametric coordinates
       to check that everything is correct ---*/

      cartCoordNew = valFfdBox->EvalCartesianCoord(paramCoord);

      /*--- Compute max difference between original value and the recomputed value ---*/

      diff = 0.0;
      for (iDim = 0; iDim < geometry->GetnDim(); iDim++)
        diff += (cartCoordNew[iDim] - cartCoord[iDim]) * (cartCoordNew[iDim] - cartCoord[iDim]);
      diff = sqrt(diff);
      myMaxDiff = max(myMaxDiff, diff);
    }
  }

#ifdef HAVE_MPI
  SU2_MPI::Allreduce(&myMaxDiff, &maxDiff, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
#else
  maxDiff = myMaxDiff;
#endif

  if (rank == MASTER_NODE)
    cout << "Update parametric coord       | FFD box: " << valFfdBox->GetTag() << ". Max Diff: " << maxDiff << "."
         << endl;
}

void CSurfaceMovement::ApplyDesignVariables(CGeometry* geometry, CConfig* config, CFreeFormDefBox** valFfdBox,
                                            unsigned short iFFDBox) {
  unsigned short iDV;

  for (iDV = 0; iDV < config->GetnDV(); iDV++) {
    switch (config->GetDesignVariable(iDV)) {
      case FFD_CONTROL_POINT_2D:
        SetFFDCPChange2D(geometry, config, valFfdBox[iFFDBox], valFfdBox, iDV, false);
        break;
      case FFD_CAMBER_2D:
        SetFFDCamber2D(geometry, config, valFfdBox[iFFDBox], valFfdBox, iDV, false);
        break;
      case FFD_THICKNESS_2D:
        SetFFDThickness2D(geometry, config, valFfdBox[iFFDBox], valFfdBox, iDV, false);
        break;
      case FFD_CONTROL_POINT:
        SetFFDCPChange(geometry, config, valFfdBox[iFFDBox], valFfdBox, iDV, false);
        break;
      case FFD_NACELLE:
        SetFFDNacelle(geometry, config, valFfdBox[iFFDBox], valFfdBox, iDV, false);
        break;
      case FFD_GULL:
        SetFFDGull(geometry, config, valFfdBox[iFFDBox], valFfdBox, iDV, false);
        break;
      case FFD_TWIST:
        SetFFDTwist(geometry, config, valFfdBox[iFFDBox], valFfdBox, iDV, false);
        break;
      case FFD_ROTATION:
        SetFFDRotation(geometry, config, valFfdBox[iFFDBox], valFfdBox, iDV, false);
        break;
      case FFD_CONTROL_SURFACE:
        SetFFDControlSurface(geometry, config, valFfdBox[iFFDBox], valFfdBox, iDV, false);
        break;
      case FFD_CAMBER:
        SetFFDCamber(geometry, config, valFfdBox[iFFDBox], valFfdBox, iDV, false);
        break;
      case FFD_THICKNESS:
        SetFFDThickness(geometry, config, valFfdBox[iFFDBox], valFfdBox, iDV, false);
        break;
      case FFD_ANGLE_OF_ATTACK:
        SetFFDAngleOfAttack(geometry, config, valFfdBox[iFFDBox], valFfdBox, iDV, false);
        break;
    }
  }
}

su2double CSurfaceMovement::SetCartesianCoord(CGeometry* geometry, CConfig* config, CFreeFormDefBox* valFfdBox,
                                              unsigned short iFFDBox, bool resetDef) {
  su2double *cartCoordNew, diff, myMaxDiff = 0.0, maxDiff, *paramCoord, varCoord[3] = {0.0, 0.0, 0.0},
                                 cartCoordOld[3] = {0.0, 0.0, 0.0};
  unsigned short iMarker, iDim;
  unsigned long iVertex, iPoint, iSurfacePoints;

  bool cylindrical = (config->GetFFDCoordSystem() == CYLINDRICAL);
  bool spherical = (config->GetFFDCoordSystem() == SPHERICAL);
  bool polar = (config->GetFFDCoordSystem() == POLAR);
  unsigned short nDim = geometry->GetnDim();

  /*--- Set to zero all the porints in varCoord, this is important when we are dealing with different boxes
    because a loop over GetnSurfacePoint is no sufficient ---*/

  if (resetDef) {
    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        geometry->vertex[iMarker][iVertex]->SetVarCoord(varCoord);
      }
    }
  }

  /*--- Recompute the cartesians coordinates ---*/

  for (iSurfacePoints = 0; iSurfacePoints < valFfdBox->GetnSurfacePoint(); iSurfacePoints++) {
    /*--- Get the marker of the surface point ---*/

    iMarker = valFfdBox->GetMarkerIndex(iSurfacePoints);

    if (config->GetMarkerAllDV(iMarker) == YES) {
      /*--- Get the vertex of the surface point ---*/

      iVertex = valFfdBox->GetVertexIndex(iSurfacePoints);
      iPoint = valFfdBox->GetPointIndex(iSurfacePoints);

      /*--- Set to zero the variation of the coordinates ---*/

      geometry->vertex[iMarker][iVertex]->SetVarCoord(varCoord);

      /*--- Get the parametric coordinate of the surface point ---*/

      paramCoord = valFfdBox->GetParametricCoord(iSurfacePoints);

      /*--- Compute the new cartesian coordinate, and set the value in
       the valFfdBox structure ---*/

      cartCoordNew = valFfdBox->EvalCartesianCoord(paramCoord);

      /*--- If polar coordinates, compute the cartesians from the polar value ---*/

      if (cylindrical) {
        su2double x0, y0, z0, xbar, ybar, zbar;
        x0 = config->GetFFDAxis(0);
        y0 = config->GetFFDAxis(1);
        z0 = config->GetFFDAxis(2);

        xbar = cartCoordNew[2];
        ybar = cartCoordNew[0] * cos(cartCoordNew[1]);
        zbar = cartCoordNew[0] * sin(cartCoordNew[1]);

        cartCoordNew[0] = xbar + x0;
        cartCoordNew[1] = ybar + y0;
        cartCoordNew[2] = zbar + z0;

      } else if (spherical || polar) {
        su2double x0, y0, z0, xbar, ybar, zbar;
        x0 = config->GetFFDAxis(0);
        y0 = config->GetFFDAxis(1);
        z0 = config->GetFFDAxis(2);

        xbar = cartCoordNew[0] * cos(cartCoordNew[2]);
        ybar = cartCoordNew[0] * cos(cartCoordNew[1]) * sin(cartCoordNew[2]);
        zbar = cartCoordNew[0] * sin(cartCoordNew[1]) * sin(cartCoordNew[2]);

        cartCoordNew[0] = xbar + x0;
        cartCoordNew[1] = ybar + y0;
        cartCoordNew[2] = zbar + z0;
      }

      valFfdBox->SetCartesianCoord(cartCoordNew, iSurfacePoints);

      /*--- Get the original cartesian coordinates of the surface point ---*/

      for (iDim = 0; iDim < nDim; iDim++) {
        cartCoordOld[iDim] = geometry->nodes->GetCoord(iPoint, iDim);
      }

      /*--- Set the value of the variation of the coordinates ---*/

      diff = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) {
        varCoord[iDim] = cartCoordNew[iDim] - cartCoordOld[iDim];
        if ((fabs(varCoord[iDim]) <= EPS) && (config->GetDirectDiff() != D_DESIGN) && (!config->GetADMode()))
          varCoord[iDim] = 0.0;
        diff += (varCoord[iDim] * varCoord[iDim]);
      }
      diff = sqrt(diff);

      myMaxDiff = max(myMaxDiff, diff);

      /*--- Set the variation of the coordinates ---*/

      geometry->vertex[iMarker][iVertex]->SetVarCoord(varCoord);
    }
  }

  SU2_MPI::Allreduce(&myMaxDiff, &maxDiff, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());

  if (rank == MASTER_NODE)
    cout << "Update cartesian coord        | FFD box: " << valFfdBox->GetTag() << ". Max Diff: " << maxDiff << "."
         << endl;

  return maxDiff;
}

bool CSurfaceMovement::SetFFDCPChange2D(CGeometry* geometry, CConfig* config, CFreeFormDefBox* valFfdBox,
                                        CFreeFormDefBox** resetFFDBox, unsigned short iDV, bool resetDef) const {
  su2double movement[3] = {0.0, 0.0, 0.0}, ampl;
  unsigned short index[3], i, j, iFFDBox, iPlane;
  string designFFDBox;
  su2double scale = config->GetOptRelaxFactor();
  bool polar = (config->GetFFDCoordSystem() == POLAR);

  /*--- Set control points to its original value (even if the
   design variable is not in this box) ---*/

  if (resetDef) {
    for (iFFDBox = 0; iFFDBox < nFFDBox; iFFDBox++) resetFFDBox[iFFDBox]->SetOriginalControlPoints();
  }

  designFFDBox = config->GetFFDTag(iDV);

  if (designFFDBox.compare(valFfdBox->GetTag()) == 0) {
    /*--- Compute deformation ---*/

    /*--- If we have only design value, than this value is the amplitude,
     * otherwise we have a general movement. ---*/

    if (config->GetnDVValue(iDV) == 1) {
      ampl = config->GetDVValue(iDV) * scale;

      if (polar) {
        movement[0] = config->GetParamDV(iDV, 3) * ampl;
        movement[1] = 0.0;
        movement[2] = config->GetParamDV(iDV, 4) * ampl;
      } else {
        movement[0] = config->GetParamDV(iDV, 3) * ampl;
        movement[1] = config->GetParamDV(iDV, 4) * ampl;
        movement[2] = 0.0;
      }

    } else {
      if (polar) {
        movement[0] = config->GetDVValue(iDV, 0);
        movement[1] = 0.0;
        movement[2] = config->GetDVValue(iDV, 1);
      } else {
        movement[0] = config->GetDVValue(iDV, 0);
        movement[1] = config->GetDVValue(iDV, 1);
        movement[2] = 0.0;
      }
    }

    if (polar) {
      index[0] = SU2_TYPE::Int(config->GetParamDV(iDV, 1));
      index[1] = 0;
      index[2] = SU2_TYPE::Int(config->GetParamDV(iDV, 2));
    } else {
      index[0] = SU2_TYPE::Int(config->GetParamDV(iDV, 1));
      index[1] = SU2_TYPE::Int(config->GetParamDV(iDV, 2));
      index[2] = 0;
    }

    /*--- Check that it is possible to move the control point ---*/

    for (iPlane = 0; iPlane < valFfdBox->GetNFixIPlane(); iPlane++) {
      if (index[0] == valFfdBox->GetFixIPlane(iPlane)) return false;
    }

    for (iPlane = 0; iPlane < valFfdBox->GetNFixJPlane(); iPlane++) {
      if (index[1] == valFfdBox->GetFixJPlane(iPlane)) return false;
    }

    for (iPlane = 0; iPlane < valFfdBox->GetNFixKPlane(); iPlane++) {
      if (index[2] == valFfdBox->GetFixKPlane(iPlane)) return false;
    }

    if ((SU2_TYPE::Int(config->GetParamDV(iDV, 1)) == -1) && (SU2_TYPE::Int(config->GetParamDV(iDV, 2)) != -1)) {
      for (i = 0; i < valFfdBox->GetlOrder(); i++) {
        index[0] = i;
        valFfdBox->SetControlPoints(index, movement);
      }
    }

    if ((SU2_TYPE::Int(config->GetParamDV(iDV, 1)) != -1) && (SU2_TYPE::Int(config->GetParamDV(iDV, 2)) == -1)) {
      for (j = 0; j < valFfdBox->GetmOrder(); j++) {
        index[1] = j;
        valFfdBox->SetControlPoints(index, movement);
      }
    }

    if ((SU2_TYPE::Int(config->GetParamDV(iDV, 1)) == -1) && (SU2_TYPE::Int(config->GetParamDV(iDV, 2)) == -1)) {
      for (i = 0; i < valFfdBox->GetlOrder(); i++) {
        index[0] = i;
        for (j = 0; j < valFfdBox->GetmOrder(); j++) {
          index[1] = j;
          valFfdBox->SetControlPoints(index, movement);
        }
      }
    }
    if ((SU2_TYPE::Int(config->GetParamDV(iDV, 1)) != -1) && (SU2_TYPE::Int(config->GetParamDV(iDV, 2)) != -1)) {
      valFfdBox->SetControlPoints(index, movement);
    }

    /*--- Upper surface ---*/

    if (polar)
      index[1] = 1;
    else
      index[2] = 1;

    if ((SU2_TYPE::Int(config->GetParamDV(iDV, 1)) == -1) && (SU2_TYPE::Int(config->GetParamDV(iDV, 2)) != -1)) {
      for (i = 0; i < valFfdBox->GetlOrder(); i++) {
        index[0] = i;
        valFfdBox->SetControlPoints(index, movement);
      }
    }

    if ((SU2_TYPE::Int(config->GetParamDV(iDV, 1)) != -1) && (SU2_TYPE::Int(config->GetParamDV(iDV, 2)) == -1)) {
      for (j = 0; j < valFfdBox->GetmOrder(); j++) {
        index[1] = j;
        valFfdBox->SetControlPoints(index, movement);
      }
    }

    if ((SU2_TYPE::Int(config->GetParamDV(iDV, 1)) == -1) && (SU2_TYPE::Int(config->GetParamDV(iDV, 2)) == -1)) {
      for (i = 0; i < valFfdBox->GetlOrder(); i++) {
        index[0] = i;
        for (j = 0; j < valFfdBox->GetmOrder(); j++) {
          index[1] = j;
          valFfdBox->SetControlPoints(index, movement);
        }
      }
    }
    if ((SU2_TYPE::Int(config->GetParamDV(iDV, 1)) != -1) && (SU2_TYPE::Int(config->GetParamDV(iDV, 2)) != -1)) {
      valFfdBox->SetControlPoints(index, movement);
    }
  } else {
    return false;
  }

  return true;
}

bool CSurfaceMovement::SetFFDCPChange(CGeometry* geometry, CConfig* config, CFreeFormDefBox* valFfdBox,
                                      CFreeFormDefBox** resetFFDBox, unsigned short iDV, bool resetDef) const {
  su2double movement[3] = {0.0, 0.0, 0.0}, ampl;
  unsigned short index[3], i, j, k, iPlane, iFFDBox;
  bool checkIndex;
  string designFFDBox;
  su2double scale = config->GetOptRelaxFactor();

  /*--- Set control points to its original value (even if the
   design variable is not in this box) ---*/

  if (resetDef) {
    valFfdBox->SetOriginalControlPoints();
    for (iFFDBox = 0; iFFDBox < nFFDBox; iFFDBox++) resetFFDBox[iFFDBox]->SetOriginalControlPoints();
  }

  designFFDBox = config->GetFFDTag(iDV);

  if (designFFDBox.compare(valFfdBox->GetTag()) == 0) {
    /*--- Compute deformation ---*/

    /*--- If we have only design value, than this value is the amplitude,
     * otherwise we have a general movement. ---*/

    if (config->GetnDVValue(iDV) == 1) {
      ampl = config->GetDVValue(iDV) * scale;

      movement[0] = config->GetParamDV(iDV, 4) * ampl;
      movement[1] = config->GetParamDV(iDV, 5) * ampl;
      movement[2] = config->GetParamDV(iDV, 6) * ampl;

    } else {
      movement[0] = config->GetDVValue(iDV, 0);
      movement[1] = config->GetDVValue(iDV, 1);
      movement[2] = config->GetDVValue(iDV, 2);
    }

    index[0] = SU2_TYPE::Int(config->GetParamDV(iDV, 1));
    index[1] = SU2_TYPE::Int(config->GetParamDV(iDV, 2));
    index[2] = SU2_TYPE::Int(config->GetParamDV(iDV, 3));

    /*--- Check that it is possible to move the control point ---*/

    for (iPlane = 0; iPlane < valFfdBox->GetNFixIPlane(); iPlane++) {
      if (index[0] == valFfdBox->GetFixIPlane(iPlane)) return false;
    }

    for (iPlane = 0; iPlane < valFfdBox->GetNFixJPlane(); iPlane++) {
      if (index[1] == valFfdBox->GetFixJPlane(iPlane)) return false;
    }

    for (iPlane = 0; iPlane < valFfdBox->GetNFixKPlane(); iPlane++) {
      if (index[2] == valFfdBox->GetFixKPlane(iPlane)) return false;
    }

    if ((SU2_TYPE::Int(config->GetParamDV(iDV, 1)) == -1) && (SU2_TYPE::Int(config->GetParamDV(iDV, 2)) != -1) &&
        (SU2_TYPE::Int(config->GetParamDV(iDV, 3)) != -1)) {
      for (i = 0; i < valFfdBox->GetlOrder(); i++) {
        index[0] = i;

        checkIndex = true;
        for (iPlane = 0; iPlane < valFfdBox->GetNFixIPlane(); iPlane++) {
          if (index[0] == valFfdBox->GetFixIPlane(iPlane)) checkIndex = false;
        }

        if (checkIndex) valFfdBox->SetControlPoints(index, movement);
      }
    }

    if ((SU2_TYPE::Int(config->GetParamDV(iDV, 1)) != -1) && (SU2_TYPE::Int(config->GetParamDV(iDV, 2)) == -1) &&
        (SU2_TYPE::Int(config->GetParamDV(iDV, 3)) != -1)) {
      for (j = 0; j < valFfdBox->GetmOrder(); j++) {
        index[1] = j;

        checkIndex = true;
        for (iPlane = 0; iPlane < valFfdBox->GetNFixJPlane(); iPlane++) {
          if (index[1] == valFfdBox->GetFixJPlane(iPlane)) checkIndex = false;
        }

        if (checkIndex) valFfdBox->SetControlPoints(index, movement);
      }
    }

    if ((SU2_TYPE::Int(config->GetParamDV(iDV, 1)) != -1) && (SU2_TYPE::Int(config->GetParamDV(iDV, 2)) != -1) &&
        (SU2_TYPE::Int(config->GetParamDV(iDV, 3)) == -1)) {
      for (k = 0; k < valFfdBox->GetnOrder(); k++) {
        index[2] = k;

        checkIndex = true;
        for (iPlane = 0; iPlane < valFfdBox->GetNFixKPlane(); iPlane++) {
          if (index[2] == valFfdBox->GetFixKPlane(iPlane)) checkIndex = false;
        }

        if (checkIndex) valFfdBox->SetControlPoints(index, movement);
      }
    }

    if ((SU2_TYPE::Int(config->GetParamDV(iDV, 1)) == -1) && (SU2_TYPE::Int(config->GetParamDV(iDV, 2)) == -1) &&
        (SU2_TYPE::Int(config->GetParamDV(iDV, 3)) != -1)) {
      for (i = 0; i < valFfdBox->GetlOrder(); i++) {
        index[0] = i;
        for (j = 0; j < valFfdBox->GetmOrder(); j++) {
          index[1] = j;
          valFfdBox->SetControlPoints(index, movement);
        }
      }
    }

    if ((SU2_TYPE::Int(config->GetParamDV(iDV, 1)) != -1) && (SU2_TYPE::Int(config->GetParamDV(iDV, 2)) == -1) &&
        (SU2_TYPE::Int(config->GetParamDV(iDV, 3)) == -1)) {
      for (j = 0; j < valFfdBox->GetmOrder(); j++) {
        index[1] = j;
        for (k = 0; k < valFfdBox->GetnOrder(); k++) {
          index[2] = k;
          valFfdBox->SetControlPoints(index, movement);
        }
      }
    }

    if ((SU2_TYPE::Int(config->GetParamDV(iDV, 1)) == -1) && (SU2_TYPE::Int(config->GetParamDV(iDV, 2)) != -1) &&
        (SU2_TYPE::Int(config->GetParamDV(iDV, 3)) == -1)) {
      for (i = 0; i < valFfdBox->GetlOrder(); i++) {
        index[0] = i;
        for (k = 0; k < valFfdBox->GetnOrder(); k++) {
          index[2] = k;
          valFfdBox->SetControlPoints(index, movement);
        }
      }
    }

    if ((SU2_TYPE::Int(config->GetParamDV(iDV, 1)) != -1) && (SU2_TYPE::Int(config->GetParamDV(iDV, 2)) != -1) &&
        (SU2_TYPE::Int(config->GetParamDV(iDV, 3)) != -1)) {
      valFfdBox->SetControlPoints(index, movement);
    }

  } else {
    return false;
  }

  return true;
}

bool CSurfaceMovement::SetFFDGull(CGeometry* geometry, CConfig* config, CFreeFormDefBox* valFfdBox,
                                  CFreeFormDefBox** resetFFDBox, unsigned short iDV, bool resetDef) const {
  su2double movement[3] = {0.0, 0.0, 0.0}, ampl;
  unsigned short index[3], i, k, iPlane, iFFDBox;
  string designFFDBox;
  su2double scale = config->GetOptRelaxFactor();

  /*--- Set control points to its original value (even if the
   design variable is not in this box) ---*/

  if (resetDef) {
    valFfdBox->SetOriginalControlPoints();
    for (iFFDBox = 0; iFFDBox < nFFDBox; iFFDBox++) resetFFDBox[iFFDBox]->SetOriginalControlPoints();
  }

  designFFDBox = config->GetFFDTag(iDV);

  if (designFFDBox.compare(valFfdBox->GetTag()) == 0) {
    /*--- Compute deformation ---*/

    ampl = config->GetDVValue(iDV) * scale;

    movement[0] = 0.0;
    movement[1] = 0.0;
    movement[2] = ampl;

    /*--- Change the control points ---*/

    index[1] = SU2_TYPE::Int(config->GetParamDV(iDV, 1));

    /*--- Check that it is possible to move the control point ---*/

    for (iPlane = 0; iPlane < valFfdBox->GetNFixJPlane(); iPlane++) {
      if (index[1] == valFfdBox->GetFixJPlane(iPlane)) return false;
    }

    for (i = 0; i < valFfdBox->GetlOrder(); i++) {
      index[0] = i;
      for (k = 0; k < valFfdBox->GetnOrder(); k++) {
        index[2] = k;
        valFfdBox->SetControlPoints(index, movement);
      }
    }

  } else {
    return false;
  }

  return true;
}

bool CSurfaceMovement::SetFFDNacelle(CGeometry* geometry, CConfig* config, CFreeFormDefBox* valFfdBox,
                                     CFreeFormDefBox** resetFFDBox, unsigned short iDV, bool resetDef) const {
  su2double movement[3] = {0.0, 0.0, 0.0}, ampl;
  unsigned short index[3], i, j, k, iPlane, iFFDBox, theta, thetaMax;
  string designFFDBox;
  bool sameCP = false;
  su2double scale = config->GetOptRelaxFactor();

  /*--- Set control points to its original value (even if the
   design variable is not in this box) ---*/

  if (resetDef) {
    valFfdBox->SetOriginalControlPoints();
    for (iFFDBox = 0; iFFDBox < nFFDBox; iFFDBox++) resetFFDBox[iFFDBox]->SetOriginalControlPoints();
  }

  designFFDBox = config->GetFFDTag(iDV);

  if (designFFDBox.compare(valFfdBox->GetTag()) == 0) {
    /*--- Compute deformation ---*/

    ampl = config->GetDVValue(iDV) * scale;

    movement[0] = config->GetParamDV(iDV, 4) * ampl;
    movement[1] = 0.0;
    movement[2] = config->GetParamDV(iDV, 5) * ampl;

    index[0] = SU2_TYPE::Int(config->GetParamDV(iDV, 1));
    index[1] = SU2_TYPE::Int(config->GetParamDV(iDV, 2));
    index[2] = SU2_TYPE::Int(config->GetParamDV(iDV, 3));
    if (index[1] == SU2_TYPE::Int(valFfdBox->GetmOrder()) - index[1] - 1) sameCP = true;

    thetaMax = 2;
    if (sameCP) thetaMax = 1;

    for (theta = 0; theta < thetaMax; theta++) {
      if (theta == 1) index[1] = SU2_TYPE::Int(valFfdBox->GetmOrder()) - index[1] - 1;

      /*--- Check that it is possible to move the control point ---*/

      for (iPlane = 0; iPlane < valFfdBox->GetNFixIPlane(); iPlane++) {
        if (index[0] == valFfdBox->GetFixIPlane(iPlane)) return false;
      }

      for (iPlane = 0; iPlane < valFfdBox->GetNFixJPlane(); iPlane++) {
        if (index[1] == valFfdBox->GetFixJPlane(iPlane)) return false;
      }

      for (iPlane = 0; iPlane < valFfdBox->GetNFixKPlane(); iPlane++) {
        if (index[2] == valFfdBox->GetFixKPlane(iPlane)) return false;
      }

      if ((SU2_TYPE::Int(config->GetParamDV(iDV, 1)) == -1) && (SU2_TYPE::Int(config->GetParamDV(iDV, 2)) != -1) &&
          (SU2_TYPE::Int(config->GetParamDV(iDV, 3)) != -1)) {
        for (i = 0; i < valFfdBox->GetlOrder(); i++) {
          index[0] = i;
          valFfdBox->SetControlPoints(index, movement);
        }
      }

      if ((SU2_TYPE::Int(config->GetParamDV(iDV, 1)) != -1) && (SU2_TYPE::Int(config->GetParamDV(iDV, 2)) == -1) &&
          (SU2_TYPE::Int(config->GetParamDV(iDV, 3)) != -1)) {
        for (j = 0; j < valFfdBox->GetmOrder(); j++) {
          index[1] = j;
          valFfdBox->SetControlPoints(index, movement);
        }
      }

      if ((SU2_TYPE::Int(config->GetParamDV(iDV, 1)) != -1) && (SU2_TYPE::Int(config->GetParamDV(iDV, 2)) != -1) &&
          (SU2_TYPE::Int(config->GetParamDV(iDV, 3)) == -1)) {
        for (k = 0; k < valFfdBox->GetnOrder(); k++) {
          index[2] = k;
          valFfdBox->SetControlPoints(index, movement);
        }
      }

      if ((SU2_TYPE::Int(config->GetParamDV(iDV, 1)) == -1) && (SU2_TYPE::Int(config->GetParamDV(iDV, 2)) == -1) &&
          (SU2_TYPE::Int(config->GetParamDV(iDV, 3)) != -1)) {
        for (i = 0; i < valFfdBox->GetlOrder(); i++) {
          index[0] = i;
          for (j = 0; j < valFfdBox->GetmOrder(); j++) {
            index[1] = j;
            valFfdBox->SetControlPoints(index, movement);
          }
        }
      }

      if ((SU2_TYPE::Int(config->GetParamDV(iDV, 1)) != -1) && (SU2_TYPE::Int(config->GetParamDV(iDV, 2)) == -1) &&
          (SU2_TYPE::Int(config->GetParamDV(iDV, 3)) == -1)) {
        for (j = 0; j < valFfdBox->GetmOrder(); j++) {
          index[1] = j;
          for (k = 0; k < valFfdBox->GetnOrder(); k++) {
            index[2] = k;
            valFfdBox->SetControlPoints(index, movement);
          }
        }
      }

      if ((SU2_TYPE::Int(config->GetParamDV(iDV, 1)) == -1) && (SU2_TYPE::Int(config->GetParamDV(iDV, 2)) != -1) &&
          (SU2_TYPE::Int(config->GetParamDV(iDV, 3)) == -1)) {
        for (i = 0; i < valFfdBox->GetlOrder(); i++) {
          index[0] = i;
          for (k = 0; k < valFfdBox->GetnOrder(); k++) {
            index[2] = k;
            valFfdBox->SetControlPoints(index, movement);
          }
        }
      }

      if ((SU2_TYPE::Int(config->GetParamDV(iDV, 1)) != -1) && (SU2_TYPE::Int(config->GetParamDV(iDV, 2)) != -1) &&
          (SU2_TYPE::Int(config->GetParamDV(iDV, 3)) != -1)) {
        valFfdBox->SetControlPoints(index, movement);
      }
    }

  } else {
    return false;
  }

  return true;
}

bool CSurfaceMovement::SetFFDCamber2D(CGeometry* geometry, CConfig* config, CFreeFormDefBox* valFfdBox,
                                      CFreeFormDefBox** resetFFDBox, unsigned short iDV, bool resetDef) const {
  su2double ampl, movement[3] = {0.0, 0.0, 0.0};
  unsigned short index[3], kIndex, iFFDBox;
  string designFFDBox;
  su2double scale = config->GetOptRelaxFactor();

  /*--- Set control points to its original value (even if the
   design variable is not in this box) ---*/

  if (resetDef) {
    for (iFFDBox = 0; iFFDBox < nFFDBox; iFFDBox++) resetFFDBox[iFFDBox]->SetOriginalControlPoints();
  }

  designFFDBox = config->GetFFDTag(iDV);

  if (designFFDBox.compare(valFfdBox->GetTag()) == 0) {
    for (kIndex = 0; kIndex < 2; kIndex++) {
      ampl = config->GetDVValue(iDV) * scale;

      movement[0] = 0.0;
      if (kIndex == 0)
        movement[1] = ampl;
      else
        movement[1] = ampl;
      movement[2] = 0.0;

      index[0] = SU2_TYPE::Int(config->GetParamDV(iDV, 1));
      index[1] = kIndex;
      index[2] = 0;
      valFfdBox->SetControlPoints(index, movement);

      index[2] = 1;
      valFfdBox->SetControlPoints(index, movement);
    }

  } else {
    return false;
  }

  return true;
}

bool CSurfaceMovement::SetFFDThickness2D(CGeometry* geometry, CConfig* config, CFreeFormDefBox* valFfdBox,
                                         CFreeFormDefBox** resetFFDBox, unsigned short iDV, bool resetDef) const {
  su2double ampl, movement[3] = {0.0, 0.0, 0.0};
  unsigned short index[3], kIndex, iFFDBox;
  string designFFDBox;
  su2double scale = config->GetOptRelaxFactor();

  /*--- Set control points to its original value (even if the
   design variable is not in this box) ---*/

  if (resetDef) {
    for (iFFDBox = 0; iFFDBox < nFFDBox; iFFDBox++) resetFFDBox[iFFDBox]->SetOriginalControlPoints();
  }

  designFFDBox = config->GetFFDTag(iDV);

  if (designFFDBox.compare(valFfdBox->GetTag()) == 0) {
    for (kIndex = 0; kIndex < 2; kIndex++) {
      ampl = config->GetDVValue(iDV) * scale;

      movement[0] = 0.0;
      if (kIndex == 0)
        movement[1] = -ampl;
      else
        movement[1] = ampl;
      movement[2] = 0.0;

      index[0] = SU2_TYPE::Int(config->GetParamDV(iDV, 1));
      index[1] = kIndex;
      index[2] = 0;
      valFfdBox->SetControlPoints(index, movement);

      index[2] = 1;
      valFfdBox->SetControlPoints(index, movement);
    }

  } else {
    return false;
  }

  return true;
}

bool CSurfaceMovement::SetFFDCamber(CGeometry* geometry, CConfig* config, CFreeFormDefBox* valFfdBox,
                                    CFreeFormDefBox** resetFFDBox, unsigned short iDV, bool resetDef) const {
  su2double ampl, movement[3] = {0.0, 0.0, 0.0};
  unsigned short index[3], kIndex, iPlane, iFFDBox;
  string designFFDBox;
  su2double scale = config->GetOptRelaxFactor();

  /*--- Set control points to its original value (even if the
   design variable is not in this box) ---*/

  if (resetDef) {
    for (iFFDBox = 0; iFFDBox < nFFDBox; iFFDBox++) resetFFDBox[iFFDBox]->SetOriginalControlPoints();
  }

  designFFDBox = config->GetFFDTag(iDV);

  if (designFFDBox.compare(valFfdBox->GetTag()) == 0) {
    /*--- Check that it is possible to move the control point ---*/

    for (kIndex = 0; kIndex < 2; kIndex++) {
      index[0] = SU2_TYPE::Int(config->GetParamDV(iDV, 1));
      index[1] = SU2_TYPE::Int(config->GetParamDV(iDV, 2));
      index[2] = kIndex;

      for (iPlane = 0; iPlane < valFfdBox->GetNFixIPlane(); iPlane++) {
        if (index[0] == valFfdBox->GetFixIPlane(iPlane)) return false;
      }

      for (iPlane = 0; iPlane < valFfdBox->GetNFixJPlane(); iPlane++) {
        if (index[1] == valFfdBox->GetFixJPlane(iPlane)) return false;
      }

      for (iPlane = 0; iPlane < valFfdBox->GetNFixKPlane(); iPlane++) {
        if (index[2] == valFfdBox->GetFixKPlane(iPlane)) return false;
      }
    }

    for (kIndex = 0; kIndex < 2; kIndex++) {
      ampl = config->GetDVValue(iDV) * scale;

      index[0] = SU2_TYPE::Int(config->GetParamDV(iDV, 1));
      index[1] = SU2_TYPE::Int(config->GetParamDV(iDV, 2));
      index[2] = kIndex;

      movement[0] = 0.0;
      movement[1] = 0.0;
      if (kIndex == 0)
        movement[2] = ampl;
      else
        movement[2] = ampl;

      valFfdBox->SetControlPoints(index, movement);
    }

  } else {
    return false;
  }

  return true;
}

void CSurfaceMovement::SetFFDAngleOfAttack(CGeometry* geometry, CConfig* config, CFreeFormDefBox* valFfdBox,
                                           CFreeFormDefBox** resetFFDBox, unsigned short iDV, bool resetDef) {
  su2double scale = config->GetOptRelaxFactor();

  su2double ampl = config->GetDVValue(iDV) * scale;

  config->SetAoAOffset(ampl);
}

bool CSurfaceMovement::SetFFDThickness(CGeometry* geometry, CConfig* config, CFreeFormDefBox* valFfdBox,
                                       CFreeFormDefBox** resetFFDBox, unsigned short iDV, bool resetDef) const {
  su2double ampl, movement[3] = {0.0, 0.0, 0.0};
  unsigned short index[3], kIndex, iPlane, iFFDBox;
  string designFFDBox;
  su2double scale = config->GetOptRelaxFactor();

  /*--- Set control points to its original value (even if the
   design variable is not in this box) ---*/

  if (resetDef) {
    for (iFFDBox = 0; iFFDBox < nFFDBox; iFFDBox++) resetFFDBox[iFFDBox]->SetOriginalControlPoints();
  }

  designFFDBox = config->GetFFDTag(iDV);

  if (designFFDBox.compare(valFfdBox->GetTag()) == 0) {
    /*--- Check that it is possible to move the control point ---*/

    for (kIndex = 0; kIndex < 2; kIndex++) {
      index[0] = SU2_TYPE::Int(config->GetParamDV(iDV, 1));
      index[1] = SU2_TYPE::Int(config->GetParamDV(iDV, 2));
      index[2] = kIndex;

      for (iPlane = 0; iPlane < valFfdBox->GetNFixIPlane(); iPlane++) {
        if (index[0] == valFfdBox->GetFixIPlane(iPlane)) return false;
      }

      for (iPlane = 0; iPlane < valFfdBox->GetNFixJPlane(); iPlane++) {
        if (index[1] == valFfdBox->GetFixJPlane(iPlane)) return false;
      }

      for (iPlane = 0; iPlane < valFfdBox->GetNFixKPlane(); iPlane++) {
        if (index[2] == valFfdBox->GetFixKPlane(iPlane)) return false;
      }
    }

    for (kIndex = 0; kIndex < 2; kIndex++) {
      ampl = config->GetDVValue(iDV) * scale;

      index[0] = SU2_TYPE::Int(config->GetParamDV(iDV, 1));
      index[1] = SU2_TYPE::Int(config->GetParamDV(iDV, 2));
      index[2] = kIndex;

      movement[0] = 0.0;
      movement[1] = 0.0;
      if (kIndex == 0)
        movement[2] = -ampl;
      else
        movement[2] = ampl;

      valFfdBox->SetControlPoints(index, movement);
    }

  } else {
    return false;
  }

  return true;
}

bool CSurfaceMovement::SetFFDTwist(CGeometry* geometry, CConfig* config, CFreeFormDefBox* valFfdBox,
                                   CFreeFormDefBox** resetFFDBox, unsigned short iDV, bool resetDef) const {
  unsigned short iOrder, jOrder, kOrder;
  su2double x, y, z, movement[3], segmentP0[3], segmentP1[3], planeP0[3], planeNormal[3], variableP0, variableP1,
      intersection[3], variableInterp;
  unsigned short index[3], iPlane, iFFDBox;
  string designFFDBox;
  su2double scale = config->GetOptRelaxFactor();

  /*--- Set control points to its original value (even if the
   design variable is not in this box) ---*/

  if (resetDef) {
    for (iFFDBox = 0; iFFDBox < nFFDBox; iFFDBox++) resetFFDBox[iFFDBox]->SetOriginalControlPoints();
  }

  designFFDBox = config->GetFFDTag(iDV);

  if (designFFDBox.compare(valFfdBox->GetTag()) == 0) {
    /*--- Check that it is possible to move the control point ---*/

    jOrder = SU2_TYPE::Int(config->GetParamDV(iDV, 1));
    for (iPlane = 0; iPlane < valFfdBox->GetNFixJPlane(); iPlane++) {
      if (jOrder == valFfdBox->GetFixJPlane(iPlane)) return false;
    }

    /*--- Line plane intersection to find the origin of rotation ---*/

    segmentP0[0] = config->GetParamDV(iDV, 2);
    segmentP0[1] = config->GetParamDV(iDV, 3);
    segmentP0[2] = config->GetParamDV(iDV, 4);

    segmentP1[0] = config->GetParamDV(iDV, 5);
    segmentP1[1] = config->GetParamDV(iDV, 6);
    segmentP1[2] = config->GetParamDV(iDV, 7);

    iOrder = 0;
    jOrder = SU2_TYPE::Int(config->GetParamDV(iDV, 1));
    kOrder = 0;
    su2double* coord = valFfdBox->GetCoordControlPoints(iOrder, jOrder, kOrder);
    planeP0[0] = coord[0];
    planeP0[1] = coord[1];
    planeP0[2] = coord[2];
    planeNormal[0] = 0.0;
    planeNormal[1] = 1.0;
    planeNormal[2] = 0.0;

    variableP0 = 0.0;
    variableP1 = 0.0;

    intersection[0] = 0.0;
    intersection[1] = 0.0;
    intersection[2] = 0.0;

    bool result = geometry->SegmentIntersectsPlane(segmentP0, segmentP1, variableP0, variableP1, planeP0, planeNormal,
                                                   intersection, variableInterp);

    if (result) {
      /*--- xyz-coordinates of a point on the line of rotation. ---*/

      su2double a = intersection[0];
      su2double b = intersection[1];
      su2double c = intersection[2];

      /*--- xyz-coordinate of the line's direction vector. ---*/

      su2double u = planeNormal[0];
      su2double v = planeNormal[1];
      su2double w = planeNormal[2];

      /*--- The angle of rotation is computed based on a characteristic length of the wing,
       otherwise it is difficult to compare with other length based design variables. ---*/

      su2double refLength = config->GetRefLength();
      su2double theta = atan(config->GetDVValue(iDV) * scale / refLength);

      /*--- An intermediate value used in computations. ---*/

      su2double u2 = u * u;
      su2double v2 = v * v;
      su2double w2 = w * w;
      su2double l2 = u2 + v2 + w2;
      su2double l = sqrt(l2);
      su2double cosT;
      su2double sinT;

      /*--- Change the value of the control point if move is true ---*/

      jOrder = SU2_TYPE::Int(config->GetParamDV(iDV, 1));
      for (iOrder = 0; iOrder < valFfdBox->GetlOrder(); iOrder++)
        for (kOrder = 0; kOrder < valFfdBox->GetnOrder(); kOrder++) {
          index[0] = iOrder;
          index[1] = jOrder;
          index[2] = kOrder;
          su2double* coord = valFfdBox->GetCoordControlPoints(iOrder, jOrder, kOrder);
          x = coord[0];
          y = coord[1];
          z = coord[2];

          cosT = cos(theta);
          sinT = sin(theta);

          movement[0] = a * (v2 + w2) + u * (-b * v - c * w + u * x + v * y + w * z) +
                        (-a * (v2 + w2) + u * (b * v + c * w - v * y - w * z) + (v2 + w2) * x) * cosT +
                        l * (-c * v + b * w - w * y + v * z) * sinT;
          movement[0] = movement[0] / l2 - x;

          movement[1] = b * (u2 + w2) + v * (-a * u - c * w + u * x + v * y + w * z) +
                        (-b * (u2 + w2) + v * (a * u + c * w - u * x - w * z) + (u2 + w2) * y) * cosT +
                        l * (c * u - a * w + w * x - u * z) * sinT;
          movement[1] = movement[1] / l2 - y;

          movement[2] = c * (u2 + v2) + w * (-a * u - b * v + u * x + v * y + w * z) +
                        (-c * (u2 + v2) + w * (a * u + b * v - u * x - v * y) + (u2 + v2) * z) * cosT +
                        l * (-b * u + a * v - v * x + u * y) * sinT;
          movement[2] = movement[2] / l2 - z;

          /*--- Check that it is possible to move the control point ---*/

          for (iPlane = 0; iPlane < valFfdBox->GetNFixIPlane(); iPlane++) {
            if (iOrder == valFfdBox->GetFixIPlane(iPlane)) {
              movement[0] = 0.0;
              movement[1] = 0.0;
              movement[2] = 0.0;
            }
          }

          for (iPlane = 0; iPlane < valFfdBox->GetNFixKPlane(); iPlane++) {
            if (kOrder == valFfdBox->GetFixKPlane(iPlane)) {
              movement[0] = 0.0;
              movement[1] = 0.0;
              movement[2] = 0.0;
            }
          }

          valFfdBox->SetControlPoints(index, movement);
        }
    }

  } else {
    return false;
  }

  return true;
}

bool CSurfaceMovement::SetFFDRotation(CGeometry* geometry, CConfig* config, CFreeFormDefBox* valFfdBox,
                                      CFreeFormDefBox** resetFFDBox, unsigned short iDV, bool resetDef) const {
  unsigned short iOrder, jOrder, kOrder;
  su2double movement[3] = {0.0, 0.0, 0.0}, x, y, z;
  unsigned short index[3], iFFDBox;
  string designFFDBox;
  su2double scale = config->GetOptRelaxFactor();

  /*--- Set control points to its original value (even if the
   design variable is not in this box) ---*/

  if (resetDef) {
    for (iFFDBox = 0; iFFDBox < nFFDBox; iFFDBox++) resetFFDBox[iFFDBox]->SetOriginalControlPoints();
  }

  designFFDBox = config->GetFFDTag(iDV);

  if (designFFDBox.compare(valFfdBox->GetTag()) == 0) {
    /*--- xyz-coordinates of a point on the line of rotation. ---*/

    su2double a = config->GetParamDV(iDV, 1);
    su2double b = config->GetParamDV(iDV, 2);
    su2double c = config->GetParamDV(iDV, 3);

    /*--- xyz-coordinate of the line's direction vector. ---*/

    su2double u = config->GetParamDV(iDV, 4) - config->GetParamDV(iDV, 1);
    su2double v = config->GetParamDV(iDV, 5) - config->GetParamDV(iDV, 2);
    su2double w = config->GetParamDV(iDV, 6) - config->GetParamDV(iDV, 3);

    /*--- The angle of rotation. ---*/

    su2double theta = config->GetDVValue(iDV) * scale * PI_NUMBER / 180.0;

    /*--- An intermediate value used in computations. ---*/

    su2double u2 = u * u;
    su2double v2 = v * v;
    su2double w2 = w * w;
    su2double cosT = cos(theta);
    su2double sinT = sin(theta);
    su2double l2 = u2 + v2 + w2;
    su2double l = sqrt(l2);

    /*--- Change the value of the control point if move is true ---*/

    for (iOrder = 0; iOrder < valFfdBox->GetlOrder(); iOrder++)
      for (jOrder = 0; jOrder < valFfdBox->GetmOrder(); jOrder++)
        for (kOrder = 0; kOrder < valFfdBox->GetnOrder(); kOrder++) {
          index[0] = iOrder;
          index[1] = jOrder;
          index[2] = kOrder;
          su2double* coord = valFfdBox->GetCoordControlPoints(iOrder, jOrder, kOrder);
          x = coord[0];
          y = coord[1];
          z = coord[2];
          movement[0] = a * (v2 + w2) + u * (-b * v - c * w + u * x + v * y + w * z) +
                        (-a * (v2 + w2) + u * (b * v + c * w - v * y - w * z) + (v2 + w2) * x) * cosT +
                        l * (-c * v + b * w - w * y + v * z) * sinT;
          movement[0] = movement[0] / l2 - x;

          movement[1] = b * (u2 + w2) + v * (-a * u - c * w + u * x + v * y + w * z) +
                        (-b * (u2 + w2) + v * (a * u + c * w - u * x - w * z) + (u2 + w2) * y) * cosT +
                        l * (c * u - a * w + w * x - u * z) * sinT;
          movement[1] = movement[1] / l2 - y;

          movement[2] = c * (u2 + v2) + w * (-a * u - b * v + u * x + v * y + w * z) +
                        (-c * (u2 + v2) + w * (a * u + b * v - u * x - v * y) + (u2 + v2) * z) * cosT +
                        l * (-b * u + a * v - v * x + u * y) * sinT;
          movement[2] = movement[2] / l2 - z;

          valFfdBox->SetControlPoints(index, movement);
        }
  } else {
    return false;
  }

  return true;
}

bool CSurfaceMovement::SetFFDControlSurface(CGeometry* geometry, CConfig* config, CFreeFormDefBox* valFfdBox,
                                            CFreeFormDefBox** resetFFDBox, unsigned short iDV, bool resetDef) const {
  unsigned short iOrder, jOrder, kOrder;
  su2double movement[3] = {0.0, 0.0, 0.0}, x, y, z;
  unsigned short index[3], iFFDBox;
  string designFFDBox;
  su2double scale = config->GetOptRelaxFactor();

  /*--- Set control points to its original value (even if the
   design variable is not in this box) ---*/

  if (resetDef) {
    for (iFFDBox = 0; iFFDBox < nFFDBox; iFFDBox++) resetFFDBox[iFFDBox]->SetOriginalControlPoints();
  }

  designFFDBox = config->GetFFDTag(iDV);

  if (designFFDBox.compare(valFfdBox->GetTag()) == 0) {
    /*--- xyz-coordinates of a point on the line of rotation. ---*/

    su2double a = config->GetParamDV(iDV, 1);
    su2double b = config->GetParamDV(iDV, 2);
    su2double c = config->GetParamDV(iDV, 3);

    /*--- xyz-coordinate of the line's direction vector. ---*/

    su2double u = config->GetParamDV(iDV, 4) - config->GetParamDV(iDV, 1);
    su2double v = config->GetParamDV(iDV, 5) - config->GetParamDV(iDV, 2);
    su2double w = config->GetParamDV(iDV, 6) - config->GetParamDV(iDV, 3);

    /*--- The angle of rotation. ---*/

    su2double theta = -config->GetDVValue(iDV) * scale * PI_NUMBER / 180.0;

    /*--- An intermediate value used in computations. ---*/

    su2double u2 = u * u;
    su2double v2 = v * v;
    su2double w2 = w * w;
    su2double cosT = cos(theta);
    su2double sinT = sin(theta);
    su2double l2 = u2 + v2 + w2;
    su2double l = sqrt(l2);

    /*--- Change the value of the control point if move is true ---*/

    for (iOrder = 0; iOrder < valFfdBox->GetlOrder() - 2; iOrder++)
      for (jOrder = 2; jOrder < valFfdBox->GetmOrder() - 2; jOrder++)
        for (kOrder = 0; kOrder < valFfdBox->GetnOrder(); kOrder++) {
          index[0] = iOrder;
          index[1] = jOrder;
          index[2] = kOrder;
          su2double* coord = valFfdBox->GetCoordControlPoints(iOrder, jOrder, kOrder);
          x = coord[0];
          y = coord[1];
          z = coord[2];
          movement[0] = a * (v2 + w2) + u * (-b * v - c * w + u * x + v * y + w * z) +
                        (-a * (v2 + w2) + u * (b * v + c * w - v * y - w * z) + (v2 + w2) * x) * cosT +
                        l * (-c * v + b * w - w * y + v * z) * sinT;
          movement[0] = movement[0] / l2 - x;

          movement[1] = b * (u2 + w2) + v * (-a * u - c * w + u * x + v * y + w * z) +
                        (-b * (u2 + w2) + v * (a * u + c * w - u * x - w * z) + (u2 + w2) * y) * cosT +
                        l * (c * u - a * w + w * x - u * z) * sinT;
          movement[1] = movement[1] / l2 - y;

          movement[2] = c * (u2 + v2) + w * (-a * u - b * v + u * x + v * y + w * z) +
                        (-c * (u2 + v2) + w * (a * u + b * v - u * x - v * y) + (u2 + v2) * z) * cosT +
                        l * (-b * u + a * v - v * x + u * y) * sinT;
          movement[2] = movement[2] / l2 - z;

          valFfdBox->SetControlPoints(index, movement);
        }
  } else {
    return false;
  }

  return true;
}

void CSurfaceMovement::SetAngleOfAttack(CGeometry* boundary, CConfig* config, unsigned short iDV, bool resetDef) {
  su2double scale = config->GetOptRelaxFactor();
  su2double ampl = config->GetDVValue(iDV) * scale;
  config->SetAoAOffset(ampl);
}

void CSurfaceMovement::SetHicksHenne(CGeometry* boundary, CConfig* config, unsigned short iDV, bool resetDef) {
  unsigned long iVertex;
  unsigned short iMarker;
  su2double varCoord[3] = {0.0, 0.0, 0.0}, varCoord2[3] = {0.0, 0.0, 0.0}, *coord2, *normal2, ek, fk,
            coord[3] = {0.0, 0.0, 0.0}, normal[3] = {0.0, 0.0, 0.0}, tpCoord[2] = {0.0, 0.0}, lpCoord[2] = {0.0, 0.0},
            distance, chord, aoA, valCos, valSin;

  bool upper = true;
  su2double scale = config->GetOptRelaxFactor();

  /*--- Reset airfoil deformation if first deformation or if it required by the solver ---*/

  if ((iDV == 0) || (resetDef)) {
    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++)
      for (iVertex = 0; iVertex < boundary->nVertex[iMarker]; iVertex++) {
        varCoord[0] = 0.0;
        varCoord[1] = 0.0;
        varCoord[2] = 0.0;
        boundary->vertex[iMarker][iVertex]->SetVarCoord(varCoord);
      }
  }

  /*--- Compute the angle of attack to apply the deformation ---*/

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllDV(iMarker) == YES) {
      coord2 = boundary->vertex[iMarker][0]->GetCoord();
      tpCoord[0] = coord2[0];
      tpCoord[1] = coord2[1];
      for (iVertex = 1; iVertex < boundary->nVertex[iMarker]; iVertex++) {
        coord2 = boundary->vertex[iMarker][iVertex]->GetCoord();
        if (coord2[0] > tpCoord[0]) {
          tpCoord[0] = coord2[0];
          tpCoord[1] = coord2[1];
        }
      }
    }
  }

#ifdef HAVE_MPI

  int iProcessor, nProcessor = size;
  su2double *bufferSendCoord, *bufferReceiveCoord;

  bufferReceiveCoord = new su2double[nProcessor * 2];
  bufferSendCoord = new su2double[2];

  bufferSendCoord[0] = tpCoord[0];
  bufferSendCoord[1] = tpCoord[1];

  SU2_MPI::Allgather(bufferSendCoord, 2, MPI_DOUBLE, bufferReceiveCoord, 2, MPI_DOUBLE, SU2_MPI::GetComm());

  tpCoord[0] = bufferReceiveCoord[0];
  tpCoord[1] = bufferReceiveCoord[1];
  for (iProcessor = 1; iProcessor < nProcessor; iProcessor++) {
    coord[0] = bufferReceiveCoord[iProcessor * 2 + 0];
    coord[1] = bufferReceiveCoord[iProcessor * 2 + 1];
    if (coord[0] > tpCoord[0]) {
      tpCoord[0] = coord[0];
      tpCoord[1] = coord[1];
    }
  }

  delete[] bufferSendCoord;
  delete[] bufferReceiveCoord;

#endif

  chord = 0.0;
  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllDV(iMarker) == YES) {
      for (iVertex = 0; iVertex < boundary->nVertex[iMarker]; iVertex++) {
        coord2 = boundary->vertex[iMarker][iVertex]->GetCoord();
        distance = sqrt(pow(coord2[0] - tpCoord[0], 2.0) + pow(coord2[1] - tpCoord[1], 2.0));
        if (chord < distance) {
          chord = distance;
          lpCoord[0] = coord2[0];
          lpCoord[1] = coord2[1];
        }
      }
    }
  }

#ifdef HAVE_MPI

  bufferReceiveCoord = new su2double[nProcessor * 2];
  bufferSendCoord = new su2double[2];

  bufferSendCoord[0] = lpCoord[0];
  bufferSendCoord[1] = lpCoord[1];

  SU2_MPI::Allgather(bufferSendCoord, 2, MPI_DOUBLE, bufferReceiveCoord, 2, MPI_DOUBLE, SU2_MPI::GetComm());

  chord = 0.0;
  for (iProcessor = 0; iProcessor < nProcessor; iProcessor++) {
    coord[0] = bufferReceiveCoord[iProcessor * 2 + 0];
    coord[1] = bufferReceiveCoord[iProcessor * 2 + 1];
    distance = sqrt(pow(coord[0] - tpCoord[0], 2.0) + pow(coord[1] - tpCoord[1], 2.0));
    if (chord < distance) {
      chord = distance;
      lpCoord[0] = coord[0];
      lpCoord[1] = coord[1];
    }
  }

  delete[] bufferSendCoord;
  delete[] bufferReceiveCoord;

#endif

  aoA = atan((lpCoord[1] - tpCoord[1]) / (tpCoord[0] - lpCoord[0])) * 180 / PI_NUMBER;

  /*--- WARNING: aoA currently overwritten to zero. ---*/
  aoA = 0.0;

  /*--- Perform multiple airfoil deformation ---*/

  su2double ampl = config->GetDVValue(iDV) * scale;
  su2double xk = config->GetParamDV(iDV, 1);
  const su2double t2 = 3.0;

  if (config->GetParamDV(iDV, 0) == NO) {
    upper = false;
  }
  if (config->GetParamDV(iDV, 0) == YES) {
    upper = true;
  }

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    for (iVertex = 0; iVertex < boundary->nVertex[iMarker]; iVertex++) {
      varCoord[0] = 0.0;
      varCoord[1] = 0.0;
      varCoord[2] = 0.0;

      if (config->GetMarkerAllDV(iMarker) == YES) {
        coord2 = boundary->vertex[iMarker][iVertex]->GetCoord();
        normal2 = boundary->vertex[iMarker][iVertex]->GetNormal();

        /*--- The Hicks Henne bump functions should be applied to a basic airfoil without aoA,
         and unitary chord, a tranformation is required ---*/

        valCos = cos(aoA * PI_NUMBER / 180.0);
        valSin = sin(aoA * PI_NUMBER / 180.0);

        coord[0] = coord2[0] * valCos - coord2[1] * valSin;
        coord[0] = max(0.0, coord[0]);  // coord x should be always positive
        coord[1] = coord2[1] * valCos + coord2[0] * valSin;

        normal[0] = normal2[0] * valCos - normal2[1] * valSin;
        normal[1] = normal2[1] * valCos + normal2[0] * valSin;

        /*--- Bump computation ---*/

        ek = log10(0.5) / log10(xk);
        if (coord[0] > 10 * EPS)
          fk = pow(sin(PI_NUMBER * pow(coord[0], ek)), t2);
        else
          fk = 0.0;

        /*--- Upper and lower surface ---*/

        if ((upper) && (normal[1] > 0)) {
          varCoord[1] = ampl * fk;
        }
        if ((!upper) && (normal[1] < 0)) {
          varCoord[1] = -ampl * fk;
        }
      }

      /*--- Apply the transformation to the coordinate variation ---*/

      valCos = cos(-aoA * PI_NUMBER / 180.0);
      valSin = sin(-aoA * PI_NUMBER / 180.0);

      varCoord2[0] = varCoord[0] * valCos - varCoord[1] * valSin;
      varCoord2[1] = varCoord[1] * valCos + varCoord[0] * valSin;

      boundary->vertex[iMarker][iVertex]->AddVarCoord(varCoord2);
    }
  }
}

void CSurfaceMovement::SetSurfaceBump(CGeometry* boundary, CConfig* config, unsigned short iDV, bool resetDef) {
  unsigned long iVertex;
  unsigned short iMarker;
  su2double varCoord[3] = {0.0, 0.0, 0.0}, ek, fk, *coord, xCoord;
  su2double scale = config->GetOptRelaxFactor();

  /*--- Reset airfoil deformation if first deformation or if it required by the solver ---*/

  if ((iDV == 0) || (resetDef)) {
    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++)
      for (iVertex = 0; iVertex < boundary->nVertex[iMarker]; iVertex++) {
        varCoord[0] = 0.0;
        varCoord[1] = 0.0;
        varCoord[2] = 0.0;
        boundary->vertex[iMarker][iVertex]->SetVarCoord(varCoord);
      }
  }

  /*--- Perform multiple airfoil deformation ---*/

  su2double ampl = config->GetDVValue(iDV) * scale;
  su2double xStart = config->GetParamDV(iDV, 0);
  su2double xEnd = config->GetParamDV(iDV, 1);
  su2double bumpSize = xEnd - xStart;
  su2double bumpLoc = xStart;
  su2double xk = config->GetParamDV(iDV, 2);
  const su2double t2 = 3.0;

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    for (iVertex = 0; iVertex < boundary->nVertex[iMarker]; iVertex++) {
      varCoord[0] = 0.0;
      varCoord[1] = 0.0;
      varCoord[2] = 0.0;

      if (config->GetMarkerAllDV(iMarker) == YES) {
        coord = boundary->vertex[iMarker][iVertex]->GetCoord();

        xCoord = (coord[0] - bumpLoc);
        ek = log10(0.5) / log10((xk - bumpLoc + EPS) / bumpSize);
        if (xCoord > 0.0)
          fk = pow(sin(PI_NUMBER * pow((xCoord + EPS) / bumpSize, ek)), t2);
        else
          fk = 0.0;

        if ((xCoord <= 0.0) || (xCoord >= bumpSize))
          varCoord[1] = 0.0;
        else {
          varCoord[1] = ampl * fk;
        }
      }

      boundary->vertex[iMarker][iVertex]->AddVarCoord(varCoord);
    }
  }
}

void CSurfaceMovement::SetCST(CGeometry* boundary, CConfig* config, unsigned short iDV, bool resetDef) {
  unsigned long iVertex;
  unsigned short iMarker;
  su2double varCoord[3] = {0.0, 0.0, 0.0}, varCoord2[3] = {0.0, 0.0, 0.0}, *coord2, *normal2, fk,
            coord[3] = {0.0, 0.0, 0.0}, normal[3] = {0.0, 0.0, 0.0}, tpCoord[2] = {0.0, 0.0}, lpCoord[2] = {0.0, 0.0},
            distance, chord, aoA, valCos, valSin;

  bool upper = true;
  su2double scale = config->GetOptRelaxFactor();

  /*--- Reset airfoil deformation if first deformation or if it required by the solver ---*/

  if ((iDV == 0) || (resetDef)) {
    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++)
      for (iVertex = 0; iVertex < boundary->nVertex[iMarker]; iVertex++) {
        varCoord[0] = 0.0;
        varCoord[1] = 0.0;
        varCoord[2] = 0.0;
        boundary->vertex[iMarker][iVertex]->SetVarCoord(varCoord);
      }
  }

  /*--- Compute the angle of attack to apply the deformation ---*/

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllDV(iMarker) == YES) {
      coord2 = boundary->vertex[iMarker][0]->GetCoord();
      tpCoord[0] = coord2[0];
      tpCoord[1] = coord2[1];
      for (iVertex = 1; iVertex < boundary->nVertex[iMarker]; iVertex++) {
        coord2 = boundary->vertex[iMarker][iVertex]->GetCoord();
        if (coord2[0] > tpCoord[0]) {
          tpCoord[0] = coord2[0];
          tpCoord[1] = coord2[1];
        }
      }
    }
  }

#ifdef HAVE_MPI

  int iProcessor, nProcessor = size;
  su2double *bufferSendCoord, *bufferReceiveCoord;

  bufferReceiveCoord = new su2double[nProcessor * 2];
  bufferSendCoord = new su2double[2];

  bufferSendCoord[0] = tpCoord[0];
  bufferSendCoord[1] = tpCoord[1];

  SU2_MPI::Allgather(bufferSendCoord, 2, MPI_DOUBLE, bufferReceiveCoord, 2, MPI_DOUBLE, SU2_MPI::GetComm());

  tpCoord[0] = bufferReceiveCoord[0];
  tpCoord[1] = bufferReceiveCoord[1];
  for (iProcessor = 1; iProcessor < nProcessor; iProcessor++) {
    coord[0] = bufferReceiveCoord[iProcessor * 2 + 0];
    coord[1] = bufferReceiveCoord[iProcessor * 2 + 1];
    if (coord[0] > tpCoord[0]) {
      tpCoord[0] = coord[0];
      tpCoord[1] = coord[1];
    }
  }

  delete[] bufferSendCoord;
  delete[] bufferReceiveCoord;

#endif

  chord = 0.0;
  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllDV(iMarker) == YES) {
      for (iVertex = 0; iVertex < boundary->nVertex[iMarker]; iVertex++) {
        coord2 = boundary->vertex[iMarker][iVertex]->GetCoord();
        distance = sqrt(pow(coord2[0] - tpCoord[0], 2.0) + pow(coord2[1] - tpCoord[1], 2.0));
        if (chord < distance) {
          chord = distance;
          lpCoord[0] = coord2[0];
          lpCoord[1] = coord2[1];
        }
      }
    }
  }

#ifdef HAVE_MPI

  bufferReceiveCoord = new su2double[nProcessor * 2];
  bufferSendCoord = new su2double[2];

  bufferSendCoord[0] = lpCoord[0];
  bufferSendCoord[1] = lpCoord[1];

  SU2_MPI::Allgather(bufferSendCoord, 2, MPI_DOUBLE, bufferReceiveCoord, 2, MPI_DOUBLE, SU2_MPI::GetComm());

  chord = 0.0;
  for (iProcessor = 0; iProcessor < nProcessor; iProcessor++) {
    coord[0] = bufferReceiveCoord[iProcessor * 2 + 0];
    coord[1] = bufferReceiveCoord[iProcessor * 2 + 1];
    distance = sqrt(pow(coord[0] - tpCoord[0], 2.0) + pow(coord[1] - tpCoord[1], 2.0));
    if (chord < distance) {
      chord = distance;
      lpCoord[0] = coord[0];
      lpCoord[1] = coord[1];
    }
  }

  delete[] bufferSendCoord;
  delete[] bufferReceiveCoord;

#endif

  aoA = atan((lpCoord[1] - tpCoord[1]) / (tpCoord[0] - lpCoord[0])) * 180 / PI_NUMBER;

  /*--- WARNING: aoA currently overwritten to zero. ---*/
  aoA = 0.0;

  /*--- Perform multiple airfoil deformation ---*/

  su2double ampl = config->GetDVValue(iDV) * scale;
  su2double kulfanNum = config->GetParamDV(iDV, 1) - 1.0;
  su2double maxKulfanNum = config->GetParamDV(iDV, 2) - 1.0;
  if (kulfanNum < 0) {
    std::cout << "Warning: Kulfan number should be greater than 1." << std::endl;
  }
  if (kulfanNum > maxKulfanNum) {
    std::cout << "Warning: Kulfan number should be less than provided maximum." << std::endl;
  }

  if (config->GetParamDV(iDV, 0) == NO) {
    upper = false;
  }
  if (config->GetParamDV(iDV, 0) == YES) {
    upper = true;
  }

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    for (iVertex = 0; iVertex < boundary->nVertex[iMarker]; iVertex++) {
      varCoord[0] = 0.0;
      varCoord[1] = 0.0;
      varCoord[2] = 0.0;

      if (config->GetMarkerAllDV(iMarker) == YES) {
        coord2 = boundary->vertex[iMarker][iVertex]->GetCoord();
        normal2 = boundary->vertex[iMarker][iVertex]->GetNormal();

        /*--- The CST functions should be applied to a basic airfoil without aoA,
         and unitary chord, a tranformation is required ---*/

        valCos = cos(aoA * PI_NUMBER / 180.0);
        valSin = sin(aoA * PI_NUMBER / 180.0);

        coord[0] = coord2[0] * valCos - coord2[1] * valSin;
        coord[0] = max(0.0, coord[0]);  // coord x should be always positive
        coord[1] = coord2[1] * valCos + coord2[0] * valSin;

        normal[0] = normal2[0] * valCos - normal2[1] * valSin;
        normal[1] = normal2[1] * valCos + normal2[0] * valSin;

        /*--- CST computation ---*/
        su2double factN = 1;
        su2double factCst = 1;
        su2double factCstN = 1;

        for (int i = 1; i <= maxKulfanNum; i++) {
          factN = factN * i;
        }
        for (int i = 1; i <= kulfanNum; i++) {
          factCst = factCst * i;
        }
        for (int i = 1; i <= maxKulfanNum - kulfanNum; i++) {
          factCstN = factCstN * i;
        }

        // CST method only for 2D NACA type airfoils
        su2double n1, n2;
        n1 = 0.5;
        n2 = 1.0;

        /*--- Upper and lower surface change in coordinates based on CST equations by Kulfan et. al
         * (www.brendakulfan.com/docs/CST3.pdf)  ---*/
        fk = pow(coord[0], n1) * pow((1 - coord[0]), n2) * factN / (factCst * (factCstN)) * pow(coord[0], kulfanNum) *
             pow((1 - coord[0]), (maxKulfanNum - (kulfanNum)));

        if ((upper) && (normal[1] > 0)) {
          varCoord[1] = ampl * fk;
        }

        if ((!upper) && (normal[1] < 0)) {
          varCoord[1] = ampl * fk;
        }
      }

      /*--- Apply the transformation to the coordinate variation ---*/

      valCos = cos(-aoA * PI_NUMBER / 180.0);
      valSin = sin(-aoA * PI_NUMBER / 180.0);

      varCoord2[0] = varCoord[0] * valCos - varCoord[1] * valSin;
      varCoord2[1] = varCoord[1] * valCos + varCoord[0] * valSin;

      boundary->vertex[iMarker][iVertex]->AddVarCoord(varCoord2);
    }
  }
}

void CSurfaceMovement::SetRotation(CGeometry* boundary, CConfig* config, unsigned short iDV, bool resetDef) {
  unsigned long iVertex;
  unsigned short iMarker;
  su2double varCoord[3] = {0.0, 0.0, 0.0}, *coord;
  su2double movement[3] = {0.0, 0.0, 0.0}, x, y, z;
  su2double scale = config->GetOptRelaxFactor();

  /*--- Reset airfoil deformation if first deformation or if it required by the solver ---*/

  if ((iDV == 0) || (resetDef)) {
    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++)
      for (iVertex = 0; iVertex < boundary->nVertex[iMarker]; iVertex++) {
        varCoord[0] = 0.0;
        varCoord[1] = 0.0;
        varCoord[2] = 0.0;
        boundary->vertex[iMarker][iVertex]->SetVarCoord(varCoord);
      }
  }

  /*--- xyz-coordinates of a point on the line of rotation. */

  su2double a = config->GetParamDV(iDV, 0);
  su2double b = config->GetParamDV(iDV, 1);
  su2double c = 0.0;
  if (boundary->GetnDim() == 3) c = config->GetParamDV(0, 2);

  /*--- xyz-coordinate of the line's direction vector. ---*/

  su2double u = config->GetParamDV(iDV, 3) - config->GetParamDV(iDV, 0);
  su2double v = config->GetParamDV(iDV, 4) - config->GetParamDV(iDV, 1);
  su2double w = 1.0;
  if (boundary->GetnDim() == 3) w = config->GetParamDV(iDV, 5) - config->GetParamDV(iDV, 2);

  /*--- The angle of rotation. ---*/

  su2double theta = config->GetDVValue(iDV) * scale * PI_NUMBER / 180.0;

  /*--- An intermediate value used in computations. ---*/

  su2double u2 = u * u;
  su2double v2 = v * v;
  su2double w2 = w * w;
  su2double cosT = cos(theta);
  su2double sinT = sin(theta);
  su2double l2 = u2 + v2 + w2;
  su2double l = sqrt(l2);

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++)
    for (iVertex = 0; iVertex < boundary->nVertex[iMarker]; iVertex++) {
      varCoord[0] = 0.0;
      varCoord[1] = 0.0;
      varCoord[2] = 0.0;
      if (config->GetMarkerAllDV(iMarker) == YES) {
        coord = boundary->vertex[iMarker][iVertex]->GetCoord();
        x = coord[0];
        y = coord[1];
        z = coord[2];

        movement[0] = a * (v2 + w2) + u * (-b * v - c * w + u * x + v * y + w * z) +
                      (-a * (v2 + w2) + u * (b * v + c * w - v * y - w * z) + (v2 + w2) * x) * cosT +
                      l * (-c * v + b * w - w * y + v * z) * sinT;
        movement[0] = movement[0] / l2 - x;

        movement[1] = b * (u2 + w2) + v * (-a * u - c * w + u * x + v * y + w * z) +
                      (-b * (u2 + w2) + v * (a * u + c * w - u * x - w * z) + (u2 + w2) * y) * cosT +
                      l * (c * u - a * w + w * x - u * z) * sinT;
        movement[1] = movement[1] / l2 - y;

        movement[2] = c * (u2 + v2) + w * (-a * u - b * v + u * x + v * y + w * z) +
                      (-c * (u2 + v2) + w * (a * u + b * v - u * x - v * y) + (u2 + v2) * z) * cosT +
                      l * (-b * u + a * v - v * x + u * y) * sinT;
        if (boundary->GetnDim() == 3)
          movement[2] = movement[2] / l2 - z;
        else
          movement[2] = 0.0;

        varCoord[0] = movement[0];
        varCoord[1] = movement[1];
        if (boundary->GetnDim() == 3) varCoord[2] = movement[2];
      }
      boundary->vertex[iMarker][iVertex]->AddVarCoord(varCoord);
    }
}

void CSurfaceMovement::SetTranslation(CGeometry* boundary, CConfig* config, unsigned short iDV, bool resetDef) {
  unsigned long iVertex;
  unsigned short iMarker;
  su2double varCoord[3] = {0.0, 0.0, 0.0};
  su2double scale = config->GetOptRelaxFactor();
  su2double ampl = config->GetDVValue(iDV) * scale;

  /*--- Reset airfoil deformation if first deformation or if it required by the solver ---*/

  if ((iDV == 0) || (resetDef)) {
    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++)
      for (iVertex = 0; iVertex < boundary->nVertex[iMarker]; iVertex++) {
        varCoord[0] = 0.0;
        varCoord[1] = 0.0;
        varCoord[2] = 0.0;
        boundary->vertex[iMarker][iVertex]->SetVarCoord(varCoord);
      }
  }

  su2double xDispl = config->GetParamDV(iDV, 0);
  su2double yDispl = config->GetParamDV(iDV, 1);
  su2double zDispl = 0;
  if (boundary->GetnDim() == 3) zDispl = config->GetParamDV(iDV, 2);

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++)
    for (iVertex = 0; iVertex < boundary->nVertex[iMarker]; iVertex++) {
      varCoord[0] = 0.0;
      varCoord[1] = 0.0;
      varCoord[2] = 0.0;
      if (config->GetMarkerAllDV(iMarker) == YES) {
        varCoord[0] = ampl * xDispl;
        varCoord[1] = ampl * yDispl;
        if (boundary->GetnDim() == 3) varCoord[2] = ampl * zDispl;
      }
      boundary->vertex[iMarker][iVertex]->AddVarCoord(varCoord);
    }
}

void CSurfaceMovement::SetScale(CGeometry* boundary, CConfig* config, unsigned short iDV, bool resetDef) {
  unsigned long iVertex;
  unsigned short iMarker;
  su2double varCoord[3] = {0.0, 0.0, 0.0}, x, y, z, *coord;
  su2double scale = config->GetOptRelaxFactor();
  su2double ampl = config->GetDVValue(iDV) * scale;

  /*--- Reset airfoil deformation if first deformation or if it required by the solver ---*/

  if ((iDV == 0) || (resetDef)) {
    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++)
      for (iVertex = 0; iVertex < boundary->nVertex[iMarker]; iVertex++) {
        varCoord[0] = 0.0;
        varCoord[1] = 0.0;
        varCoord[2] = 0.0;
        boundary->vertex[iMarker][iVertex]->SetVarCoord(varCoord);
      }
  }

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++)
    for (iVertex = 0; iVertex < boundary->nVertex[iMarker]; iVertex++) {
      varCoord[0] = 0.0;
      varCoord[1] = 0.0;
      varCoord[2] = 0.0;
      if (config->GetMarkerAllDV(iMarker) == YES) {
        coord = boundary->vertex[iMarker][iVertex]->GetCoord();
        x = coord[0];
        y = coord[1];
        z = coord[2];
        varCoord[0] = (ampl - 1.0) * x;
        varCoord[1] = (ampl - 1.0) * y;
        if (boundary->GetnDim() == 3) varCoord[2] = (ampl - 1.0) * z;
      }
      boundary->vertex[iMarker][iVertex]->AddVarCoord(varCoord);
    }
}

void CSurfaceMovement::AeroelasticDeform(CGeometry* geometry, CConfig* config, unsigned long timeIter,
                                         unsigned short iMarker, unsigned short iMarkerMonitoring,
                                         vector<su2double>& displacements) {
  /* The sign conventions of these are those of the Typical Section Wing Model, below the signs are corrected */
  su2double dh = -displacements[0];      // relative plunge
  su2double dalpha = -displacements[1];  // relative pitch
  su2double dhX, dhY;
  su2double center[2];
  unsigned short iDim;
  su2double lref = config->GetLengthRef();
  su2double* coord;
  unsigned long iPoint, iVertex;
  su2double xNew, yNew;
  su2double varCoord[3];
  string monitoringTag = config->GetMarkerMonitoringTagBound(iMarkerMonitoring);

  /*--- Calculate the plunge displacement for the Typical Section Wing Model taking into account rotation ---*/
  if (config->GetKindGridMovement() == AEROELASTIC_RIGID_MOTION) {
    su2double omega, dt, psi;
    dt = config->GetDeltaUnstTimeND();
    omega = config->GetRotationRate(2) / config->GetOmegaRef();
    psi = omega * (dt * timeIter);

    /*--- Correct for the airfoil starting position (This is hardcoded in here) ---*/
    if (monitoringTag == "Airfoil1") {
      psi = psi + 0.0;
    } else if (monitoringTag == "Airfoil2") {
      psi = psi + 2.0 / 3.0 * PI_NUMBER;
    } else if (monitoringTag == "Airfoil3") {
      psi = psi + 4.0 / 3.0 * PI_NUMBER;
    } else
      cout << "WARNING: There is a marker that we are monitoring that doesn't match the values hardcoded above!"
           << endl;

    dhX = -dh * sin(psi);
    dhY = dh * cos(psi);

  } else {
    dhX = 0;
    dhY = dh;
  }

  /*--- Pitching origin from config. ---*/

  center[0] = config->GetRefOriginMomentX(iMarkerMonitoring);
  center[1] = config->GetRefOriginMomentY(iMarkerMonitoring);

  for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
    iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
    /*--- Coordinates of the current point ---*/
    coord = geometry->nodes->GetCoord(iPoint);

    /*--- Calculate non-dim. position from rotation center ---*/
    su2double r[2] = {0, 0};
    for (iDim = 0; iDim < geometry->GetnDim(); iDim++) r[iDim] = (coord[iDim] - center[iDim]) / lref;

    /*--- Compute delta of transformed point coordinates ---*/
    // The deltas are needed for the FEA grid deformation Method.
    // rotation contribution - previous position + plunging contribution
    xNew = cos(dalpha) * r[0] - sin(dalpha) * r[1] - r[0] + dhX;
    yNew = sin(dalpha) * r[0] + cos(dalpha) * r[1] - r[1] + dhY;

    varCoord[0] = xNew;
    varCoord[1] = yNew;
    varCoord[2] = 0.0;

    /*--- Store new delta node locations for the surface ---*/
    geometry->vertex[iMarker][iVertex]->SetVarCoord(varCoord);
  }
  /*--- Set the elastic axis to the new location after incrementing the position with the plunge ---*/
  config->SetRefOriginMomentX(iMarkerMonitoring, center[0] + dhX);
  config->SetRefOriginMomentY(iMarkerMonitoring, center[1] + dhY);
}

void CSurfaceMovement::SetBoundaryFlutter3D(CGeometry* geometry, CConfig* config, CFreeFormDefBox** valFfdBox,
                                            unsigned long iter, unsigned short iZone) {
  su2double omega, deltaT;
  su2double alpha, alphaNew, alphaOld;
  su2double timeNew, timeOld;
  su2double capOmega[3], ampl[3];
  su2double deg2rad = PI_NUMBER / 180.0;
  bool adjoint = (config->GetContinuousAdjoint() || config->GetDiscreteAdjoint());
  unsigned short iDim = 0;

  /*--- Retrieve values from the config file ---*/

  deltaT = config->GetDeltaUnstTimeND();

  /*--- Pitching origin, frequency, and amplitude from config. ---*/

  for (iDim = 0; iDim < 3; iDim++) {
    capOmega[iDim] = config->GetPitchingOmega(iDim) / config->GetOmegaRef();
    ampl[iDim] = config->GetPitchingAmpl(iDim) * deg2rad;
  }

  /*--- Compute delta time based on physical time step ---*/

  if (adjoint) {
    /*--- For the unsteady adjoint, we integrate backwards through
     physical time, so perform mesh motion in reverse. ---*/

    unsigned long nFlowIter = config->GetnTimeIter();
    unsigned long directIter = nFlowIter - iter - 1;
    timeNew = static_cast<su2double>(directIter) * deltaT;
    timeOld = timeNew;
    if (iter != 0) timeOld = (static_cast<su2double>(directIter) + 1.0) * deltaT;
  } else {
    /*--- Forward time for the direct problem ---*/

    timeNew = static_cast<su2double>(iter) * deltaT;
    timeOld = timeNew;
    if (iter != 0) timeOld = (static_cast<su2double>(iter) - 1.0) * deltaT;
  }

  /*--- Update the pitching angle at this time step. Flip sign for
   nose-up positive convention. ---*/

  omega = capOmega[2];
  alphaNew = ampl[2] * sin(omega * timeNew);
  alphaOld = ampl[2] * sin(omega * timeOld);
  alpha = (1E-10 + (alphaNew - alphaOld)) * (-PI_NUMBER / 180.0);

  if (rank == MASTER_NODE) cout << "New dihedral angle (alpha): " << alphaNew / deg2rad << " degrees." << endl;

  unsigned short iOrder, jOrder, kOrder;
  short iFFDBox;
  su2double movement[3] = {0.0, 0.0, 0.0};
  bool* move = new bool[nFFDBox];
  auto* index = new unsigned short[3];

  move[0] = true;
  move[1] = true;
  move[2] = true;

  /*--- Change the value of the control point if move is true ---*/

  for (iFFDBox = 0; iFFDBox < nFFDBox; iFFDBox++)
    if (move[iFFDBox])
      for (iOrder = 0; iOrder < valFfdBox[iFFDBox]->GetlOrder(); iOrder++)
        for (jOrder = 0; jOrder < valFfdBox[iFFDBox]->GetmOrder(); jOrder++)
          for (kOrder = 0; kOrder < valFfdBox[iFFDBox]->GetnOrder(); kOrder++) {
            index[0] = iOrder;
            index[1] = jOrder;
            index[2] = kOrder;
            su2double* coord = valFfdBox[iFFDBox]->GetCoordControlPoints(iOrder, jOrder, kOrder);
            movement[0] = 0.0;
            movement[1] = 0.0;
            movement[2] = coord[1] * tan(alpha);
            valFfdBox[iFFDBox]->SetControlPoints(index, movement);
          }

  /*--- Recompute cartesian coordinates using the new control points position ---*/

  for (iFFDBox = 0; iFFDBox < nFFDBox; iFFDBox++)
    SetCartesianCoord(geometry, config, valFfdBox[iFFDBox], iFFDBox, false);

  delete[] index;
  delete[] move;
}

void CSurfaceMovement::SetExternalDeformation(CGeometry* geometry, CConfig* config, unsigned short iZone,
                                              unsigned long iter) {
  /*--- Local variables ---*/

  unsigned short iDim, nDim;
  unsigned long iPoint = 0, flowIter = 0;
  unsigned long jPoint, globalIndex;
  su2double varCoord[3], *coordOld = nullptr, *coordNew = nullptr, center[3] = {0.0, 0.0, 0.0};
  su2double lref = config->GetLengthRef();
  su2double newCoord[3] = {0.0, 0.0, 0.0}, rotMatrix[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
  su2double r[3] = {0.0, 0.0, 0.0}, rotCoord[3] = {0.0, 0.0, 0.0};
  unsigned long iVertex;
  unsigned short iMarker;
  char buffer[50];
  string dvFilename, unstExt, textLine;
  ifstream surfacePositions;
  bool unsteady = config->GetTimeMarching() != TimeMarching::STEADY;
  bool adjoint = (config->GetContinuousAdjoint() || config->GetDiscreteAdjoint());

  /*--- Load stuff from config ---*/

  nDim = geometry->GetnDim();
  dvFilename = config->GetDVFilename();

  /*--- Set the extension for the correct unsteady mesh motion file ---*/

  if (unsteady) {
    if (adjoint) {
      /*--- For the unsteady adjoint, we integrate backwards through
       physical time, so perform mesh motion in reverse. ---*/
      unsigned long nFlowIter = config->GetnTimeIter() - 1;
      flowIter = nFlowIter - iter;
      if ((SU2_TYPE::Int(flowIter) >= 0) && (SU2_TYPE::Int(flowIter) < 10))
        SPRINTF(buffer, "_0000%d.dat", SU2_TYPE::Int(flowIter));
      if ((SU2_TYPE::Int(flowIter) >= 10) && (SU2_TYPE::Int(flowIter) < 100))
        SPRINTF(buffer, "_000%d.dat", SU2_TYPE::Int(flowIter));
      if ((SU2_TYPE::Int(flowIter) >= 100) && (SU2_TYPE::Int(flowIter) < 1000))
        SPRINTF(buffer, "_00%d.dat", SU2_TYPE::Int(flowIter));
      if ((SU2_TYPE::Int(flowIter) >= 1000) && (SU2_TYPE::Int(flowIter) < 10000))
        SPRINTF(buffer, "_0%d.dat", SU2_TYPE::Int(flowIter));
      if (SU2_TYPE::Int(flowIter) >= 10000) SPRINTF(buffer, "_%d.dat", SU2_TYPE::Int(flowIter));
      unstExt = string(buffer);
      dvFilename.append(unstExt);
    } else {
      /*--- Forward time for the direct problem ---*/
      flowIter = iter;
      if ((SU2_TYPE::Int(flowIter) >= 0) && (SU2_TYPE::Int(flowIter) < 10))
        SPRINTF(buffer, "_0000%d.dat", SU2_TYPE::Int(flowIter));
      if ((SU2_TYPE::Int(flowIter) >= 10) && (SU2_TYPE::Int(flowIter) < 100))
        SPRINTF(buffer, "_000%d.dat", SU2_TYPE::Int(flowIter));
      if ((SU2_TYPE::Int(flowIter) >= 100) && (SU2_TYPE::Int(flowIter) < 1000))
        SPRINTF(buffer, "_00%d.dat", SU2_TYPE::Int(flowIter));
      if ((SU2_TYPE::Int(flowIter) >= 1000) && (SU2_TYPE::Int(flowIter) < 10000))
        SPRINTF(buffer, "_0%d.dat", SU2_TYPE::Int(flowIter));
      if (SU2_TYPE::Int(flowIter) >= 10000) SPRINTF(buffer, "_%d.dat", SU2_TYPE::Int(flowIter));
      unstExt = string(buffer);
      dvFilename.append(unstExt);
    }

    if (rank == MASTER_NODE)
      cout << "Reading in the arbitrary mesh motion from direct iteration " << flowIter << "." << endl;
  }

  /*--- Open the motion file ---*/

  surfacePositions.open(dvFilename.data(), ios::in);

  /*--- Throw error if there is no file ---*/

  if (surfacePositions.fail()) {
    SU2_MPI::Error(string("There is no surface positions file ") + dvFilename, CURRENT_FUNCTION);
  }

  /*--- Read in and store the new mesh node locations ---*/

  while (getline(surfacePositions, textLine)) {
    istringstream pointLine(textLine);
    if (nDim == 2) pointLine >> iPoint >> newCoord[0] >> newCoord[1];
    if (nDim == 3) pointLine >> iPoint >> newCoord[0] >> newCoord[1] >> newCoord[2];
    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if ((config->GetMarkerAllDV(iMarker) == YES && config->GetKindSU2() == Su2Component::SU2_DEF) ||
          (config->GetMarkerAllMoving(iMarker) == YES && config->GetKindSU2() == Su2Component::SU2_CFD)) {
        for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
          jPoint = geometry->vertex[iMarker][iVertex]->GetNode();
          globalIndex = geometry->nodes->GetGlobalIndex(jPoint);
          if (globalIndex == iPoint) {
            geometry->vertex[iMarker][iVertex]->SetVarCoord(newCoord);
            break;
          }
        }
      }
    }
  }

  /*--- Close the surface positions file ---*/

  surfacePositions.close();

  /*--- If rotating as well, prepare the rotation matrix ---*/

  if (config->GetKindGridMovement() == EXTERNAL_ROTATION) {
    /*--- Variables needed only for rotation ---*/

    su2double omega[3], dt;
    su2double dtheta, dphi, dpsi, cosTheta, sinTheta;
    su2double cosPhi, sinPhi, cosPsi, sinPsi;

    /*--- center of rotation & angular velocity vector from config ---*/
    center[0] = config->GetMotionOrigin(0);
    center[1] = config->GetMotionOrigin(1);
    center[2] = config->GetMotionOrigin(2);

    /*--- Angular velocity vector from config ---*/

    dt = static_cast<su2double>(iter) * config->GetDeltaUnstTimeND();
    omega[0] = config->GetRotationRate(0);
    omega[1] = config->GetRotationRate(1);
    omega[2] = config->GetRotationRate(2);

    /*--- For the unsteady adjoint, use reverse time ---*/
    if (adjoint) {
      /*--- Set the first adjoint mesh position to the final direct one ---*/
      if (iter == 0) dt = ((su2double)config->GetnTimeIter() - 1) * dt;
      /*--- Reverse the rotation direction for the adjoint ---*/
      else
        dt = -1.0 * dt;
    } else {
      /*--- No rotation at all for the first direct solution ---*/
      if (iter == 0) dt = 0;
    }

    /*--- Compute delta change in the angle about the x, y, & z axes. ---*/

    dtheta = omega[0] * dt;
    dphi = omega[1] * dt;
    dpsi = omega[2] * dt;

    /*--- Store angles separately for clarity. Compute sines/cosines. ---*/

    cosTheta = cos(dtheta);
    cosPhi = cos(dphi);
    cosPsi = cos(dpsi);
    sinTheta = sin(dtheta);
    sinPhi = sin(dphi);
    sinPsi = sin(dpsi);

    /*--- Compute the rotation matrix. Note that the implicit
     ordering is rotation about the x-axis, y-axis, then z-axis. ---*/

    rotMatrix[0][0] = cosPhi * cosPsi;
    rotMatrix[1][0] = cosPhi * sinPsi;
    rotMatrix[2][0] = -sinPhi;

    rotMatrix[0][1] = sinTheta * sinPhi * cosPsi - cosTheta * sinPsi;
    rotMatrix[1][1] = sinTheta * sinPhi * sinPsi + cosTheta * cosPsi;
    rotMatrix[2][1] = sinTheta * cosPhi;

    rotMatrix[0][2] = cosTheta * sinPhi * cosPsi + sinTheta * sinPsi;
    rotMatrix[1][2] = cosTheta * sinPhi * sinPsi - sinTheta * cosPsi;
    rotMatrix[2][2] = cosTheta * cosPhi;
  }

  /*--- Loop through to find only moving surface markers ---*/

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if ((config->GetMarkerAllDV(iMarker) == YES && config->GetKindSU2() == Su2Component::SU2_DEF) ||
        (config->GetMarkerAllMoving(iMarker) == YES && config->GetKindSU2() == Su2Component::SU2_CFD)) {
      /*--- Loop over all surface points for this marker ---*/

      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        /*--- Get current and new coordinates from file ---*/

        coordOld = geometry->nodes->GetCoord(iPoint);
        coordNew = geometry->vertex[iMarker][iVertex]->GetVarCoord();

        /*--- If we're also rotating, multiply each point by the
         rotation matrix. It is assumed that the coordinates in
         coordOld have already been rotated using SetRigid_Rotation(). ---*/

        if (config->GetKindGridMovement() == EXTERNAL_ROTATION) {
          /*--- Calculate non-dim. position from rotation center ---*/

          for (iDim = 0; iDim < nDim; iDim++) r[iDim] = (coordNew[iDim] - center[iDim]) / lref;
          if (nDim == 2) r[nDim] = 0.0;

          /*--- Compute transformed point coordinates ---*/

          rotCoord[0] = rotMatrix[0][0] * r[0] + rotMatrix[0][1] * r[1] + rotMatrix[0][2] * r[2] + center[0];

          rotCoord[1] = rotMatrix[1][0] * r[0] + rotMatrix[1][1] * r[1] + rotMatrix[1][2] * r[2] + center[1];

          rotCoord[2] = rotMatrix[2][0] * r[0] + rotMatrix[2][1] * r[1] + rotMatrix[2][2] * r[2] + center[2];

          /*--- Copy rotated coords back to original array for consistency ---*/
          for (iDim = 0; iDim < nDim; iDim++) coordNew[iDim] = rotCoord[iDim];
        }

        /*--- Calculate delta change in the x, y, & z directions ---*/
        for (iDim = 0; iDim < nDim; iDim++) varCoord[iDim] = (coordNew[iDim] - coordOld[iDim]) / lref;
        if (nDim == 2) varCoord[nDim] = 0.0;

        /*--- Set position changes to be applied by the spring analogy ---*/
        geometry->vertex[iMarker][iVertex]->SetVarCoord(varCoord);
      }
    }
  }
}

void CSurfaceMovement::SetHicksHenneCamber(CGeometry* boundary, CConfig* config) {
  unsigned long iVertex;
  unsigned short iMarker, nDVCamber = 0;
  su2double varCoord[3] = {0.0, 0.0, 0.0}, varCoordTrans[3] = {0.0, 0.0, 0.0}, *coordTrans, *normalTrans, ek, fk,
            coord[3] = {0.0, 0.0, 0.0}, tpCoord[2] = {0.0, 0.0}, lpCoord[2] = {0.0, 0.0}, ustpCoord[2] = {0.0, 0.0},
            lstpCoord[2] = {0.0, 0.0}, distance, chord, aoA, valCos, valSin;
  vector<su2double> positions, values, xCoordUpper, yCoordUpper, xCoordLower, yCoordLower;

  // --- Check if the type of design variables is only HICKS_HENNE_CAMBER ---// // TODO: Extend to CAMBER + THICKNESS
  for (unsigned short iDV = 0; iDV < config->GetnDV(); iDV++)
    if (config->GetDesignVariable(iDV) != HICKS_HENNE_CAMBER) {
      SU2_MPI::Error("'HicksHenneCamber' can not be combined with other design variables.", CURRENT_FUNCTION);
    } else {
      nDVCamber++;
    }

  positions.resize(nDVCamber);
  values.resize(nDVCamber);

  /*--- Collect the values of the Hicks-Henne camber design variables ---*/
  for (unsigned short iDV = 0, counter = 0; iDV < config->GetnDV(); iDV++) {
    if (config->GetDesignVariable(iDV) == HICKS_HENNE_CAMBER) {
      positions[counter] =
          config->GetParamDV(iDV, 0);            /*--- Position of the camber point as a fraction of the chord ---*/
      values[counter] = config->GetDVValue(iDV); /*--- Value of the deformation ---*/
      counter++;
    }
  }

  /*--- Compute the angle of attack, Leading-edge (LP) and Trailing-edge (TP) point.
        We do this for upper and lower surface separately to detect blunt trailing edges ---*/

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllDV(iMarker) == YES) {
      coordTrans = boundary->vertex[iMarker][0]->GetCoord();
      lstpCoord[0] = coordTrans[0];
      lstpCoord[1] = coordTrans[1];
      ustpCoord[0] = coordTrans[0];
      ustpCoord[1] = coordTrans[1];
      for (iVertex = 1; iVertex < boundary->nVertex[iMarker]; iVertex++) {
        coordTrans = boundary->vertex[iMarker][iVertex]->GetCoord();
        normalTrans = boundary->vertex[iMarker][0]->GetNormal();
        if ((coordTrans[0] > tpCoord[0]) && (abs(normalTrans[1]) > abs(normalTrans[0]))) {
          if (normalTrans[1] >= 0.0) {
            ustpCoord[0] = coordTrans[0];
            ustpCoord[1] = coordTrans[1];
          } else {
            lstpCoord[0] = coordTrans[0];
            lstpCoord[1] = coordTrans[1];
          }
        }
      }
    }
  }

  /*--- Correct the TP coordinates if the trailing edge is blunt ---*/
  if ((fabs(ustpCoord[0] - lstpCoord[0]) > EPS) || (fabs(ustpCoord[1] - lstpCoord[1]) > EPS)) {
    tpCoord[0] = (ustpCoord[0] + lstpCoord[0]) / 2.0;
    tpCoord[1] = (ustpCoord[1] + lstpCoord[1]) / 2.0;
  } else {
    tpCoord[0] = ustpCoord[0];
    tpCoord[1] = ustpCoord[1];
  }

  chord = 0.0;
  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllDV(iMarker) == YES) {
      for (iVertex = 0; iVertex < boundary->nVertex[iMarker]; iVertex++) {
        coordTrans = boundary->vertex[iMarker][iVertex]->GetCoord();
        distance = GeometryToolbox::Distance(2, coordTrans, tpCoord);
        if (chord < distance) {
          chord = distance;
          lpCoord[0] = coordTrans[0];
          lpCoord[1] = coordTrans[1];
        }
      }
    }
  }

  aoA = atan((lpCoord[1] - tpCoord[1]) / (tpCoord[0] - lpCoord[0])) * 180 / PI_NUMBER;

  /*--- Apply deformation based on the camberline Hicks-Henne deformation and the existing airfoil thickness
   * distribution ---*/
  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    for (iVertex = 0; iVertex < boundary->nVertex[iMarker]; iVertex++) {
      if (config->GetMarkerAllDV(iMarker) == YES) {
        coordTrans = boundary->vertex[iMarker][iVertex]->GetCoord();
        normalTrans = boundary->vertex[iMarker][iVertex]->GetNormal();

        valCos = cos(aoA * PI_NUMBER / 180.0);
        valSin = sin(aoA * PI_NUMBER / 180.0);

        /*--- Transform the coordinates ---*/
        coord[0] = (coordTrans[0] - lpCoord[0]) * valCos - (coordTrans[1] - lpCoord[1]) * valSin;
        coord[0] = max(0.0, coord[0]);  // coord x should be always positive
        coord[1] = (coordTrans[1] - lpCoord[1]) * valCos + (coordTrans[0] - lpCoord[0]) * valSin;

        /*--- Special case: surface point is part of trailing edge ---*/
        if (coord[0] > 0.99) {
          continue;
        }

        /*--- Compute the Hicks-Henne bumps ---*/
        fk = 0.0;
        for (unsigned short iDV = 0; iDV < nDVCamber; iDV++) {
          ek = log10(0.5) / log10(positions[iDV]);
          if (coord[0] > 10 * EPS) fk += pow(sin(PI_NUMBER * pow(coord[0], ek)), 3) * values[iDV];
        }
        varCoord[1] = fk;
      }

      /*--- Apply the transformation to the coordinate variation ---*/

      valCos = cos(-aoA * PI_NUMBER / 180.0);
      valSin = sin(-aoA * PI_NUMBER / 180.0);

      varCoordTrans[0] = varCoord[0] * valCos - varCoord[1] * valSin;
      varCoordTrans[1] = varCoord[1] * valCos + varCoord[0] * valSin;

      boundary->vertex[iMarker][iVertex]->SetVarCoord(varCoordTrans);
    }
  }
}

void CSurfaceMovement::SetNACA4Digits(CGeometry* boundary, CConfig* config) {
  unsigned long iVertex;
  unsigned short iMarker;
  su2double varCoord[3], *coord, *normal, ycurv, yesp;

  if (config->GetnDV() != 1) {
    cout << "This kind of design variable is not prepared for multiple deformations.";
    cin.get();
  }

  su2double ya = config->GetParamDV(0, 0) / 100.0; /*--- Maximum camber as a fraction of the chord
           (100 m is the first of the four digits) ---*/
  su2double xa = config->GetParamDV(0, 1) / 10.0;  /*--- Location of maximum camber as a fraction of
            the chord (10 p is the second digit in the NACA xxxx description) ---*/
  su2double t = config->GetParamDV(0, 2) / 100.0;  /*--- Maximum thickness as a fraction of the
              chord (so 100 t gives the last two digits in
              the NACA 4-digit denomination) ---*/

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++)
    for (iVertex = 0; iVertex < boundary->nVertex[iMarker]; iVertex++) {
      varCoord[0] = 0.0;
      varCoord[1] = 0.0;
      varCoord[2] = 0.0;
      if (config->GetMarkerAllDV(iMarker) == YES) {
        coord = boundary->vertex[iMarker][iVertex]->GetCoord();
        normal = boundary->vertex[iMarker][iVertex]->GetNormal();

        if (coord[0] < xa)
          ycurv = (2.0 * xa * coord[0] - pow(coord[0], 2.0)) * (ya / pow(xa, 2.0));
        else
          ycurv = ((1.0 - 2.0 * xa) + 2.0 * xa * coord[0] - pow(coord[0], 2.0)) * (ya / pow((1.0 - xa), 2.0));

        yesp = t * (1.4845 * sqrt(coord[0]) - 0.6300 * coord[0] - 1.7580 * pow(coord[0], 2.0) +
                    1.4215 * pow(coord[0], 3.0) - 0.518 * pow(coord[0], 4.0));

        if (normal[1] > 0) varCoord[1] = (ycurv + yesp) - coord[1];
        if (normal[1] < 0) varCoord[1] = (ycurv - yesp) - coord[1];
      }
      boundary->vertex[iMarker][iVertex]->SetVarCoord(varCoord);
    }
}

void CSurfaceMovement::SetParabolic(CGeometry* boundary, CConfig* config) {
  unsigned long iVertex;
  unsigned short iMarker;
  su2double varCoord[3], *coord, *normal;

  if (config->GetnDV() != 1) {
    cout << "This kind of design variable is not prepared for multiple deformations.";
    cin.get();
  }

  su2double c = config->GetParamDV(0, 0);         /*--- Center of the parabola ---*/
  su2double t = config->GetParamDV(0, 1) / 100.0; /*--- Thickness of the parabola ---*/

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++)
    for (iVertex = 0; iVertex < boundary->nVertex[iMarker]; iVertex++) {
      varCoord[0] = 0.0;
      varCoord[1] = 0.0;
      varCoord[2] = 0.0;
      if (config->GetMarkerAllDV(iMarker) == YES) {
        coord = boundary->vertex[iMarker][iVertex]->GetCoord();
        normal = boundary->vertex[iMarker][iVertex]->GetNormal();

        if (normal[1] > 0) {
          varCoord[1] = t * (coord[0] * coord[0] - coord[0]) / (2.0 * (c * c - c)) - coord[1];
        }
        if (normal[1] < 0) {
          varCoord[1] = t * (coord[0] - coord[0] * coord[0]) / (2.0 * (c * c - c)) - coord[1];
        }
      }
      boundary->vertex[iMarker][iVertex]->SetVarCoord(varCoord);
    }
}

void CSurfaceMovement::SetAirfoil(CGeometry* boundary, CConfig* config) {
  unsigned long iVertex, nAirfoil = 0;
  unsigned short iMarker, nUpper, nLower, iUpper, iLower, iVar, iDim;
  su2double *varCoord, *coord, newYCoord, newXCoord, *coordI, *coordIp1, yp1, ypn,
      airfoilCoord[2] = {0.0, 0.0}, factor, coeff = 10000, upper, lower, arch = 0.0, totalArch = 0.0, xI, xIp1, yI,
      yIp1;
  double airfoilScale;
  vector<su2double> svalue, xcoord, ycoord, xcoord2, ycoord2, xcoordAux, ycoordAux;
  bool addBegin = true, addEnd = true;
  char airfoilFile[256], airfoilFormat[15], meshOrientation[15], airfoilClose[15];
  ifstream airfoilFile2;
  string textLine;
  int ierr = 0;

  unsigned short nDim = boundary->GetnDim();

  varCoord = new su2double[nDim];
  for (iDim = 0; iDim < nDim; iDim++) varCoord[iDim] = 0.0;

  /*--- Get the SU2 module. SU2_CFD will use this routine for dynamically
   deforming meshes (MARKER_MOVING), while SU2_DEF will use it for deforming
   meshes after imposing design variable surface deformations (DV_MARKER). ---*/

  Su2Component kindSU2 = config->GetKindSU2();

  /*--- Read the coordinates. Two main formats:
   - Selig are in an x, y format starting from trailing edge, along the upper surface to the leading
   edge and back around the lower surface to trailing edge.
   - Lednicer are upper surface points leading edge to trailing edge and then lower surface leading
   edge to trailing edge.
   ---*/

  /*--- Open the restart file, throw an error if this fails. ---*/

  cout << "Enter the name of file with the airfoil information: ";
  ierr = scanf("%255s", airfoilFile);
  if (ierr == 0) {
    SU2_MPI::Error("No input read!!", CURRENT_FUNCTION);
  }
  airfoilFile2.open(airfoilFile, ios::in);
  if (airfoilFile2.fail()) {
    SU2_MPI::Error(string("There is no airfoil file ") + string(airfoilFile), CURRENT_FUNCTION);
  }
  cout << "Enter the format of the airfoil (Selig or Lednicer): ";
  ierr = scanf("%14s", airfoilFormat);
  if (ierr == 0) {
    SU2_MPI::Error("No input read!!", CURRENT_FUNCTION);
  }

  cout << "Thickness scaling (1.0 means no scaling)?: ";
  ierr = scanf("%lf", &airfoilScale);
  if (ierr == 0) {
    SU2_MPI::Error("No input read!!", CURRENT_FUNCTION);
  }

  cout << "Close the airfoil (Yes or No)?: ";
  ierr = scanf("%14s", airfoilClose);
  if (ierr == 0) {
    SU2_MPI::Error("No input read!!", CURRENT_FUNCTION);
  }

  cout << "Surface mesh orientation (clockwise, or anticlockwise): ";
  ierr = scanf("%14s", meshOrientation);
  if (ierr == 0) {
    SU2_MPI::Error("No input read!!", CURRENT_FUNCTION);
  }

  /*--- The first line is the header ---*/

  getline(airfoilFile2, textLine);
  cout << "File info: " << textLine << endl;

  if (strcmp(airfoilFormat, "Selig") == 0) {
    while (getline(airfoilFile2, textLine)) {
      istringstream pointLine(textLine);

      /*--- Read the x & y coordinates from this line of the file (anticlockwise) ---*/

      pointLine >> airfoilCoord[0] >> airfoilCoord[1];

      /*--- Close the arifoil ---*/

      if (strcmp(airfoilClose, "Yes") == 0)
        factor = -atan(coeff * (airfoilCoord[0] - 1.0)) * 2.0 / PI_NUMBER;
      else
        factor = 1.0;

      /*--- Store the coordinates in vectors ---*/

      xcoord.push_back(airfoilCoord[0]);
      ycoord.emplace_back(airfoilCoord[1] * factor * airfoilScale);
    }
  }
  if (strcmp(airfoilFormat, "Lednicer") == 0) {
    /*--- The second line is the number of points ---*/

    getline(airfoilFile2, textLine);
    istringstream pointLine(textLine);
    pointLine >> upper >> lower;

    nUpper = SU2_TYPE::Int(upper);
    nLower = SU2_TYPE::Int(lower);

    xcoord.resize(nUpper + nLower - 1);
    ycoord.resize(nUpper + nLower - 1);

    /*--- White line ---*/

    getline(airfoilFile2, textLine);

    for (iUpper = 0; iUpper < nUpper; iUpper++) {
      getline(airfoilFile2, textLine);
      istringstream pointLine(textLine);
      pointLine >> airfoilCoord[0] >> airfoilCoord[1];
      xcoord[nUpper - iUpper - 1] = airfoilCoord[0];

      if (strcmp(airfoilClose, "Yes") == 0)
        factor = -atan(coeff * (airfoilCoord[0] - 1.0)) * 2.0 / PI_NUMBER;
      else
        factor = 1.0;

      ycoord[nUpper - iUpper - 1] = airfoilCoord[1] * airfoilScale * factor;
    }

    getline(airfoilFile2, textLine);

    for (iLower = 0; iLower < nLower; iLower++) {
      getline(airfoilFile2, textLine);
      istringstream pointLine(textLine);
      pointLine >> airfoilCoord[0] >> airfoilCoord[1];

      if (strcmp(airfoilClose, "Yes") == 0)
        factor = -atan(coeff * (airfoilCoord[0] - 1.0)) * 2.0 / PI_NUMBER;
      else
        factor = 1.0;

      xcoord[nUpper + iLower - 1] = airfoilCoord[0];
      ycoord[nUpper + iLower - 1] = airfoilCoord[1] * airfoilScale * factor;
    }
  }

  /*--- Check the coordinate (1,0) at the beginning and end of the file ---*/

  if (xcoord[0] == 1.0) addBegin = false;
  if (xcoord[xcoord.size() - 1] == 1.0) addEnd = false;

  if (addBegin) {
    xcoord.insert(xcoord.begin(), 1.0);
    ycoord.insert(ycoord.begin(), 0.0);
  }
  if (addEnd) {
    xcoord.emplace_back(1.0);
    ycoord.emplace_back(0.0);
  }

  /*--- Change the orientation (depend on the input file, and the mesh file) ---*/

  if (strcmp(meshOrientation, "clockwise") == 0) {
    for (iVar = 0; iVar < xcoord.size(); iVar++) {
      xcoordAux.push_back(xcoord[iVar]);
      ycoordAux.push_back(ycoord[iVar]);
    }

    for (iVar = 0; iVar < xcoord.size(); iVar++) {
      xcoord[iVar] = xcoordAux[xcoord.size() - iVar - 1];
      ycoord[iVar] = ycoordAux[xcoord.size() - iVar - 1];
    }
  }

  /*--- Compute the total arch length ---*/

  arch = 0.0;
  svalue.push_back(arch);

  for (iVar = 0; iVar < xcoord.size() - 1; iVar++) {
    xI = xcoord[iVar];
    xIp1 = xcoord[iVar + 1];
    yI = ycoord[iVar];
    yIp1 = ycoord[iVar + 1];
    arch += sqrt((xIp1 - xI) * (xIp1 - xI) + (yIp1 - yI) * (yIp1 - yI));
    svalue.push_back(arch);
  }
  xI = xcoord[xcoord.size() - 1];
  xIp1 = xcoord[0];
  yI = ycoord[xcoord.size() - 1];
  yIp1 = ycoord[0];
  arch += sqrt((xIp1 - xI) * (xIp1 - xI) + (yIp1 - yI) * (yIp1 - yI));

  /*--- Non dimensionalization ---*/

  for (iVar = 0; iVar < svalue.size(); iVar++) {
    svalue[iVar] /= arch;
  }

  /*--- Close the restart file ---*/

  airfoilFile2.close();

  /*--- Create a spline for X and Y coordiantes using the arch length ---*/

  nAirfoil = svalue.size();
  yp1 = (xcoord[1] - xcoord[0]) / (svalue[1] - svalue[0]);
  ypn = (xcoord[nAirfoil - 1] - xcoord[nAirfoil - 2]) / (svalue[nAirfoil - 1] - svalue[nAirfoil - 2]);

  CCubicSpline splineX(svalue, xcoord, CCubicSpline::FIRST, yp1, CCubicSpline::FIRST, ypn);

  nAirfoil = svalue.size();
  yp1 = (ycoord[1] - ycoord[0]) / (svalue[1] - svalue[0]);
  ypn = (ycoord[nAirfoil - 1] - ycoord[nAirfoil - 2]) / (svalue[nAirfoil - 1] - svalue[nAirfoil - 2]);

  CCubicSpline splineY(svalue, ycoord, CCubicSpline::FIRST, yp1, CCubicSpline::FIRST, ypn);

  totalArch = 0.0;
  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (((config->GetMarkerAllMoving(iMarker) == YES) && (kindSU2 == Su2Component::SU2_CFD)) ||
        ((config->GetMarkerAllDV(iMarker) == YES) && (kindSU2 == Su2Component::SU2_DEF))) {
      for (iVertex = 0; iVertex < boundary->nVertex[iMarker] - 1; iVertex++) {
        coordI = boundary->vertex[iMarker][iVertex]->GetCoord();
        coordIp1 = boundary->vertex[iMarker][iVertex + 1]->GetCoord();

        xI = coordI[0];
        xIp1 = coordIp1[0];
        yI = coordI[1];
        yIp1 = coordIp1[1];

        totalArch += sqrt((xIp1 - xI) * (xIp1 - xI) + (yIp1 - yI) * (yIp1 - yI));
      }
      coordI = boundary->vertex[iMarker][boundary->nVertex[iMarker] - 1]->GetCoord();
      coordIp1 = boundary->vertex[iMarker][0]->GetCoord();
      xI = coordI[0];
      xIp1 = coordIp1[0];
      yI = coordI[1];
      yIp1 = coordIp1[1];
      totalArch += sqrt((xIp1 - xI) * (xIp1 - xI) + (yIp1 - yI) * (yIp1 - yI));
    }
  }

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    arch = 0.0;
    for (iVertex = 0; iVertex < boundary->nVertex[iMarker]; iVertex++) {
      varCoord[0] = 0.0;
      varCoord[1] = 0.0;
      varCoord[2] = 0.0;
      if (((config->GetMarkerAllMoving(iMarker) == YES) && (kindSU2 == Su2Component::SU2_CFD)) ||
          ((config->GetMarkerAllDV(iMarker) == YES) && (kindSU2 == Su2Component::SU2_DEF))) {
        coord = boundary->vertex[iMarker][iVertex]->GetCoord();

        if (iVertex == 0)
          arch = 0.0;
        else {
          coordI = boundary->vertex[iMarker][iVertex - 1]->GetCoord();
          coordIp1 = boundary->vertex[iMarker][iVertex]->GetCoord();
          xI = coordI[0];
          xIp1 = coordIp1[0];
          yI = coordI[1];
          yIp1 = coordIp1[1];
          arch += sqrt((xIp1 - xI) * (xIp1 - xI) + (yIp1 - yI) * (yIp1 - yI)) / totalArch;
        }

        newXCoord = splineX(arch);
        newYCoord = splineY(arch);

        /*--- Store the delta change in the x & y coordinates ---*/

        varCoord[0] = newXCoord - coord[0];
        varCoord[1] = newYCoord - coord[1];
      }

      boundary->vertex[iMarker][iVertex]->SetVarCoord(varCoord);
    }
  }

  delete[] varCoord;
}

void CSurfaceMovement::ReadFFDInfo(CGeometry* geometry, CConfig* config, CFreeFormDefBox** valFfdBox,
                                   const string& meshFilename) {
  string textLine, iTag;
  ifstream meshFile;
  su2double cPcoord[3], coord[] = {0, 0, 0};
  unsigned short degree[3], iFFDBox, iCornerPoints, iControlPoints, iMarker, iDegree, jDegree, kDegree, iChar,
      levelFFDBox, nParentFFDBox, iParentFFDBox, nChildFFDBox, iChildFFDBox, nMarker, *nCornerPoints, *nControlPoints;
  unsigned long iSurfacePoints, iPoint, jPoint, iVertex, nVertex, nPoint, iElem = 0, nElem, myNSurfPoints, nSurfPoints,
                                                                          *nSurfacePoints;
  su2double xCoord, yCoord;

  bool polar = (config->GetFFDCoordSystem() == POLAR);
  unsigned short nDim = geometry->GetnDim(), iDim;
  unsigned short splineOrder[3];
  unsigned short blending = 0;

  meshFile.open(meshFilename);
  if (meshFile.fail()) {
    SU2_MPI::Error("ReadFFDInfo:: There is no geometry file called " + meshFilename, CURRENT_FUNCTION);
  }

  while (getline(meshFile, textLine)) {
    /*--- Read the inner elements ---*/

    string::size_type position = textLine.find("NELEM=", 0);
    if (position != string::npos) {
      textLine.erase(0, 6);
      nElem = atoi(textLine.c_str());
      for (iElem = 0; iElem < nElem; iElem++) {
        getline(meshFile, textLine);
      }
    }

    /*--- Read the inner points ---*/

    position = textLine.find("NPOIN=", 0);
    if (position != string::npos) {
      textLine.erase(0, 6);
      nPoint = atoi(textLine.c_str());
      for (iPoint = 0; iPoint < nPoint; iPoint++) {
        getline(meshFile, textLine);
      }
    }

    /*--- Read the boundaries  ---*/

    position = textLine.find("NMARK=", 0);
    if (position != string::npos) {
      textLine.erase(0, 6);
      nMarker = atoi(textLine.c_str());
      for (iMarker = 0; iMarker < nMarker; iMarker++) {
        getline(meshFile, textLine);
        getline(meshFile, textLine);
        textLine.erase(0, 13);
        nVertex = atoi(textLine.c_str());
        for (iVertex = 0; iVertex < nVertex; iVertex++) {
          getline(meshFile, textLine);
        }
      }
    }

    /*--- Read the valFfdBox information  ---*/

    position = textLine.find("FFD_NBOX=", 0);
    if (position != string::npos) {
      textLine.erase(0, 9);
      nFFDBox = atoi(textLine.c_str());

      if (rank == MASTER_NODE) cout << nFFDBox << " Free Form Deformation boxes." << endl;

      nCornerPoints = new unsigned short[nFFDBox];
      nControlPoints = new unsigned short[nFFDBox];
      nSurfacePoints = new unsigned long[nFFDBox];

      getline(meshFile, textLine);
      textLine.erase(0, 11);
      nLevel = atoi(textLine.c_str());

      if (rank == MASTER_NODE) cout << nLevel << " Free Form Deformation nested levels." << endl;

      for (iFFDBox = 0; iFFDBox < nFFDBox; iFFDBox++) {
        /*--- Read the name of the FFD box ---*/

        getline(meshFile, textLine);
        textLine.erase(0, 8);

        /*--- Remove extra data from the valFfdBox name ---*/

        string::size_type position;
        for (iChar = 0; iChar < 20; iChar++) {
          position = textLine.find(' ', 0);
          if (position != string::npos) textLine.erase(position, 1);
          position = textLine.find('\r', 0);
          if (position != string::npos) textLine.erase(position, 1);
          position = textLine.find('\n', 0);
          if (position != string::npos) textLine.erase(position, 1);
        }

        string tagFFDBox = textLine;

        if (rank == MASTER_NODE) cout << "FFD box tag: " << tagFFDBox << ". ";

        /*--- Read the level of the FFD box ---*/

        getline(meshFile, textLine);
        textLine.erase(0, 10);
        levelFFDBox = atoi(textLine.c_str());

        if (rank == MASTER_NODE) cout << "FFD box level: " << levelFFDBox << ". ";

        /*--- Read the degree of the FFD box ---*/

        if (nDim == 2) {
          if (polar) {
            getline(meshFile, textLine);
            textLine.erase(0, 13);
            degree[0] = atoi(textLine.c_str());
            degree[1] = 1;
            getline(meshFile, textLine);
            textLine.erase(0, 13);
            degree[2] = atoi(textLine.c_str());
          } else {
            getline(meshFile, textLine);
            textLine.erase(0, 13);
            degree[0] = atoi(textLine.c_str());
            getline(meshFile, textLine);
            textLine.erase(0, 13);
            degree[1] = atoi(textLine.c_str());
            degree[2] = 1;
          }
        } else {
          getline(meshFile, textLine);
          textLine.erase(0, 13);
          degree[0] = atoi(textLine.c_str());
          getline(meshFile, textLine);
          textLine.erase(0, 13);
          degree[1] = atoi(textLine.c_str());
          getline(meshFile, textLine);
          textLine.erase(0, 13);
          degree[2] = atoi(textLine.c_str());
        }

        if (rank == MASTER_NODE) {
          if (nDim == 2) {
            if (polar)
              cout << "Degrees: " << degree[0] << ", " << degree[2] << "." << endl;
            else
              cout << "Degrees: " << degree[0] << ", " << degree[1] << "." << endl;
          } else
            cout << "Degrees: " << degree[0] << ", " << degree[1] << ", " << degree[2] << "." << endl;
        }

        getline(meshFile, textLine);
        if (textLine.substr(0, 12) != "FFD_BLENDING") {
          SU2_MPI::Error(
              string("Deprecated FFD information found in mesh file.\n") +
                  string(
                      "FFD information generated with SU2 version <= 4.3 is incompatible with the current version.") +
                  string("Run SU2_DEF again with DV_KIND= FFD_SETTING."),
              CURRENT_FUNCTION);
        }
        textLine.erase(0, 14);
        if (textLine == "BEZIER") {
          blending = BEZIER;
        }
        if (textLine == "BSPLINE_UNIFORM") {
          blending = BSPLINE_UNIFORM;
        }

        if (blending == BSPLINE_UNIFORM) {
          getline(meshFile, textLine);
          textLine.erase(0, 17);
          splineOrder[0] = atoi(textLine.c_str());
          getline(meshFile, textLine);
          textLine.erase(0, 17);
          splineOrder[1] = atoi(textLine.c_str());
          if (nDim == 3) {
            getline(meshFile, textLine);
            textLine.erase(0, 17);
            splineOrder[2] = atoi(textLine.c_str());
          } else {
            splineOrder[2] = 2;
          }
        }
        if (rank == MASTER_NODE) {
          if (blending == BSPLINE_UNIFORM) {
            cout << "FFD Blending using B-Splines. ";
            cout << "Order: " << splineOrder[0] << ", " << splineOrder[1];
            if (nDim == 3) cout << ", " << splineOrder[2];
            cout << ". " << endl;
          }
          if (blending == BEZIER) {
            cout << "FFD Blending using Bezier Curves." << endl;
          }
        }

        valFfdBox[iFFDBox] = new CFreeFormDefBox(degree, splineOrder, blending);
        valFfdBox[iFFDBox]->SetTag(tagFFDBox);
        valFfdBox[iFFDBox]->SetLevel(levelFFDBox);

        /*--- Read the number of parents boxes ---*/

        getline(meshFile, textLine);
        textLine.erase(0, 12);
        nParentFFDBox = atoi(textLine.c_str());
        if (rank == MASTER_NODE) cout << "Number of parent boxes: " << nParentFFDBox << ". ";
        for (iParentFFDBox = 0; iParentFFDBox < nParentFFDBox; iParentFFDBox++) {
          getline(meshFile, textLine);

          /*--- Remove extra data from the valFfdBox name ---*/

          string::size_type position;
          for (iChar = 0; iChar < 20; iChar++) {
            position = textLine.find(' ', 0);
            if (position != string::npos) textLine.erase(position, 1);
            position = textLine.find('\r', 0);
            if (position != string::npos) textLine.erase(position, 1);
            position = textLine.find('\n', 0);
            if (position != string::npos) textLine.erase(position, 1);
          }

          string parentFFDBox = textLine;
          valFfdBox[iFFDBox]->SetParentFFDBox(parentFFDBox);
        }

        /*--- Read the number of children boxes ---*/

        getline(meshFile, textLine);
        textLine.erase(0, 13);
        nChildFFDBox = atoi(textLine.c_str());
        if (rank == MASTER_NODE) cout << "Number of child boxes: " << nChildFFDBox << "." << endl;

        for (iChildFFDBox = 0; iChildFFDBox < nChildFFDBox; iChildFFDBox++) {
          getline(meshFile, textLine);

          /*--- Remove extra data from the valFfdBox name ---*/

          string::size_type position;
          for (iChar = 0; iChar < 20; iChar++) {
            position = textLine.find(' ', 0);
            if (position != string::npos) textLine.erase(position, 1);
            position = textLine.find('\r', 0);
            if (position != string::npos) textLine.erase(position, 1);
            position = textLine.find('\n', 0);
            if (position != string::npos) textLine.erase(position, 1);
          }

          string childFFDBox = textLine;
          valFfdBox[iFFDBox]->SetChildFFDBox(childFFDBox);
        }

        /*--- Read the number of the corner points ---*/

        getline(meshFile, textLine);
        textLine.erase(0, 18);
        nCornerPoints[iFFDBox] = atoi(textLine.c_str());
        if (rank == MASTER_NODE) cout << "Corner points: " << nCornerPoints[iFFDBox] << ". ";
        if (nDim == 2) nCornerPoints[iFFDBox] = nCornerPoints[iFFDBox] * SU2_TYPE::Int(2);

        /*--- Read the coordinates of the corner points ---*/

        if (nDim == 2) {
          if (polar) {
            getline(meshFile, textLine);
            istringstream ffdBoxLine1(textLine);
            ffdBoxLine1 >> xCoord;
            ffdBoxLine1 >> yCoord;

            cPcoord[0] = xCoord;
            cPcoord[1] = cos(0.1) * yCoord;
            cPcoord[2] = -sin(0.1) * yCoord;
            valFfdBox[iFFDBox]->SetCoordCornerPoints(coord, 4);

            cPcoord[0] = xCoord;
            cPcoord[1] = cos(0.1) * yCoord;
            cPcoord[2] = sin(0.1) * yCoord;
            valFfdBox[iFFDBox]->SetCoordCornerPoints(coord, 7);

            getline(meshFile, textLine);
            istringstream ffdBoxLine2(textLine);
            ffdBoxLine2 >> xCoord;
            ffdBoxLine2 >> yCoord;

            cPcoord[0] = xCoord;
            cPcoord[1] = cos(0.1) * yCoord;
            cPcoord[2] = -sin(0.1) * yCoord;
            valFfdBox[iFFDBox]->SetCoordCornerPoints(cPcoord, 0);

            cPcoord[0] = xCoord;
            cPcoord[1] = cos(0.1) * yCoord;
            cPcoord[2] = sin(0.1) * yCoord;
            valFfdBox[iFFDBox]->SetCoordCornerPoints(cPcoord, 3);

            getline(meshFile, textLine);
            istringstream ffdBoxLine3(textLine);
            ffdBoxLine3 >> xCoord;
            ffdBoxLine3 >> yCoord;

            cPcoord[0] = xCoord;
            cPcoord[1] = cos(0.1) * yCoord;
            cPcoord[2] = -sin(0.1) * yCoord;
            valFfdBox[iFFDBox]->SetCoordCornerPoints(cPcoord, 1);

            cPcoord[0] = xCoord;
            cPcoord[1] = cos(0.1) * yCoord;
            cPcoord[2] = sin(0.1) * yCoord;
            valFfdBox[iFFDBox]->SetCoordCornerPoints(cPcoord, 2);

            getline(meshFile, textLine);
            istringstream ffdBoxLine4(textLine);
            ffdBoxLine4 >> xCoord;
            ffdBoxLine4 >> yCoord;

            cPcoord[0] = xCoord;
            cPcoord[1] = cos(0.1) * yCoord;
            cPcoord[2] = -sin(0.1) * yCoord;
            valFfdBox[iFFDBox]->SetCoordCornerPoints(cPcoord, 5);

            cPcoord[0] = xCoord;
            cPcoord[1] = cos(0.1) * yCoord;
            cPcoord[2] = sin(0.1) * yCoord;
            valFfdBox[iFFDBox]->SetCoordCornerPoints(cPcoord, 6);

          } else {
            for (iCornerPoints = 0; iCornerPoints < nCornerPoints[iFFDBox]; iCornerPoints++) {
              if (iCornerPoints < nCornerPoints[iFFDBox] / SU2_TYPE::Int(2)) {
                getline(meshFile, textLine);
                istringstream ffdBoxLine(textLine);
                ffdBoxLine >> cPcoord[0];
                ffdBoxLine >> cPcoord[1];
                cPcoord[2] = -0.5;
              } else {
                cPcoord[0] = valFfdBox[iFFDBox]->GetCoordCornerPoints(
                    0, iCornerPoints - nCornerPoints[iFFDBox] / SU2_TYPE::Int(2));
                cPcoord[1] = valFfdBox[iFFDBox]->GetCoordCornerPoints(
                    1, iCornerPoints - nCornerPoints[iFFDBox] / SU2_TYPE::Int(2));
                cPcoord[2] = 0.5;
              }
              valFfdBox[iFFDBox]->SetCoordCornerPoints(cPcoord, iCornerPoints);
            }
          }

        } else {
          for (iCornerPoints = 0; iCornerPoints < nCornerPoints[iFFDBox]; iCornerPoints++) {
            getline(meshFile, textLine);
            istringstream ffdBoxLine(textLine);
            ffdBoxLine >> cPcoord[0];
            ffdBoxLine >> cPcoord[1];
            ffdBoxLine >> cPcoord[2];
            valFfdBox[iFFDBox]->SetCoordCornerPoints(cPcoord, iCornerPoints);
          }
        }

        /*--- Read the number of the control points ---*/

        getline(meshFile, textLine);
        textLine.erase(0, 19);
        nControlPoints[iFFDBox] = atoi(textLine.c_str());

        if (rank == MASTER_NODE) cout << "Control points: " << nControlPoints[iFFDBox] << ". ";

        /*--- Method to identify if there is a valFfdBox definition ---*/

        if (nControlPoints[iFFDBox] != 0) ffdBoxDefinition = true;

        /*--- Read the coordinates of the control points ---*/

        for (iControlPoints = 0; iControlPoints < nControlPoints[iFFDBox]; iControlPoints++) {
          getline(meshFile, textLine);
          istringstream ffdBoxLine(textLine);
          ffdBoxLine >> iDegree;
          ffdBoxLine >> jDegree;
          ffdBoxLine >> kDegree;
          ffdBoxLine >> cPcoord[0];
          ffdBoxLine >> cPcoord[1];
          ffdBoxLine >> cPcoord[2];
          valFfdBox[iFFDBox]->SetCoordControlPoints(cPcoord, iDegree, jDegree, kDegree);
          valFfdBox[iFFDBox]->SetCoordControlPointsCopy(cPcoord, iDegree, jDegree, kDegree);
        }

        getline(meshFile, textLine);
        textLine.erase(0, 19);
        nSurfacePoints[iFFDBox] = atoi(textLine.c_str());

        /*--- The surface points parametric coordinates, all the nodes read the FFD
         information but they only store their part ---*/

        myNSurfPoints = 0;
        for (iSurfacePoints = 0; iSurfacePoints < nSurfacePoints[iFFDBox]; iSurfacePoints++) {
          getline(meshFile, textLine);
          istringstream ffdBoxLine(textLine);
          ffdBoxLine >> iTag;
          ffdBoxLine >> iPoint;

          if (config->GetMarkerAllTagBound(iTag) != -1) {
            iMarker = config->GetMarkerAllTagBound(iTag);
            ffdBoxLine >> cPcoord[0];
            ffdBoxLine >> cPcoord[1];
            ffdBoxLine >> cPcoord[2];

            for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
              jPoint = geometry->vertex[iMarker][iVertex]->GetNode();
              if (iPoint == geometry->nodes->GetGlobalIndex(jPoint)) {
                for (iDim = 0; iDim < nDim; iDim++) {
                  coord[iDim] = geometry->nodes->GetCoord(jPoint, iDim);
                }
                valFfdBox[iFFDBox]->SetMarkerIndex(iMarker);
                valFfdBox[iFFDBox]->SetVertexIndex(iVertex);
                valFfdBox[iFFDBox]->SetPointIndex(jPoint);
                valFfdBox[iFFDBox]->SetParametricCoord(cPcoord);
                valFfdBox[iFFDBox]->SetCartesianCoord(coord);
                myNSurfPoints++;
              }
            }
          }
        }

        nSurfacePoints[iFFDBox] = myNSurfPoints;

#ifdef HAVE_MPI
        nSurfPoints = 0;
        SU2_MPI::Allreduce(&myNSurfPoints, &nSurfPoints, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
        if (rank == MASTER_NODE) cout << "Surface points: " << nSurfPoints << "." << endl;
#else
        nSurfPoints = myNSurfPoints;
        if (rank == MASTER_NODE) cout << "Surface points: " << nSurfPoints << "." << endl;
#endif
      }

      delete[] nCornerPoints;
      delete[] nControlPoints;
      delete[] nSurfacePoints;
    }
  }
  meshFile.close();

  if (nFFDBox == 0) {
    if (rank == MASTER_NODE) cout << "There is no FFD box definition. Just in case, check the .su2 file" << endl;
  }
}

void CSurfaceMovement::ReadFFDInfo(CGeometry* geometry, CConfig* config, CFreeFormDefBox** valFfdBox) {
  string textLine, iTag;
  ifstream meshFile;
  su2double coord[3];
  unsigned short degree[3], iFFDBox, iCornerPoints, levelFFDBox, nParentFFDBox, iParentFFDBox, nChildFFDBox,
      iChildFFDBox, *nCornerPoints;

  bool polar = (config->GetFFDCoordSystem() == POLAR);
  unsigned short nDim = geometry->GetnDim(), iDim;
  unsigned short splineOrder[3] = {2, 2, 2};

  for (iDim = 0; iDim < 3; iDim++) {
    splineOrder[iDim] = SU2_TYPE::Short(config->GetFFDBSplineOrder()[iDim]);
  }

  /*--- Read the valFfdBox information from the config file ---*/

  nFFDBox = config->GetnFFDBox();

  if (rank == MASTER_NODE) cout << nFFDBox << " Free Form Deformation boxes." << endl;

  nCornerPoints = new unsigned short[nFFDBox];

  nLevel = 1;  // Nested FFD is not active

  if (rank == MASTER_NODE) cout << nLevel << " Free Form Deformation nested levels." << endl;

  for (iFFDBox = 0; iFFDBox < nFFDBox; iFFDBox++) {
    /*--- Read the name of the FFD box ---*/

    string tagFFDBox = config->GetTagFFDBox(iFFDBox);

    if (rank == MASTER_NODE) cout << "FFD box tag: " << tagFFDBox << ". ";

    /*--- Read the level of the FFD box ---*/

    levelFFDBox = 0;  // Nested FFD is not active

    if (rank == MASTER_NODE) cout << "FFD box level: " << levelFFDBox << ". ";

    /*--- Read the degree of the FFD box ---*/

    if (nDim == 2) {
      if (polar) {
        degree[0] = config->GetDegreeFFDBox(iFFDBox, 0);
        degree[1] = 1;
        degree[2] = config->GetDegreeFFDBox(iFFDBox, 1);
      } else {
        degree[0] = config->GetDegreeFFDBox(iFFDBox, 0);
        degree[1] = config->GetDegreeFFDBox(iFFDBox, 1);
        degree[2] = 1;
      }
    } else {
      degree[0] = config->GetDegreeFFDBox(iFFDBox, 0);
      degree[1] = config->GetDegreeFFDBox(iFFDBox, 1);
      degree[2] = config->GetDegreeFFDBox(iFFDBox, 2);
    }

    if (rank == MASTER_NODE) {
      if (nDim == 2) {
        if (polar)
          cout << "Degrees: " << degree[0] << ", " << degree[2] << "." << endl;
        else
          cout << "Degrees: " << degree[0] << ", " << degree[1] << "." << endl;
      } else
        cout << "Degrees: " << degree[0] << ", " << degree[1] << ", " << degree[2] << "." << endl;
    }

    if (rank == MASTER_NODE) {
      if (config->GetFFDBlending() == BSPLINE_UNIFORM) {
        cout << "FFD Blending using B-Splines. ";
        cout << "Order: " << splineOrder[0] << ", " << splineOrder[1];
        if (nDim == 3) cout << ", " << splineOrder[2];
        cout << ". " << endl;
      }
      if (config->GetFFDBlending() == BEZIER) {
        cout << "FFD Blending using Bezier Curves." << endl;
      }
    }

    valFfdBox[iFFDBox] = new CFreeFormDefBox(degree, splineOrder, config->GetFFDBlending());
    valFfdBox[iFFDBox]->SetTag(tagFFDBox);
    valFfdBox[iFFDBox]->SetLevel(levelFFDBox);

    /*--- Read the number of parents boxes ---*/

    nParentFFDBox = 0;  // Nested FFD is not active
    if (rank == MASTER_NODE) cout << "Number of parent boxes: " << nParentFFDBox << ". ";

    for (iParentFFDBox = 0; iParentFFDBox < nParentFFDBox; iParentFFDBox++) {
      string parentFFDBox = "NONE";  // Nested FFD is not active
      valFfdBox[iFFDBox]->SetParentFFDBox(parentFFDBox);
    }

    /*--- Read the number of children boxes ---*/

    nChildFFDBox = 0;  // Nested FFD is not active
    if (rank == MASTER_NODE) cout << "Number of child boxes: " << nChildFFDBox << "." << endl;

    for (iChildFFDBox = 0; iChildFFDBox < nChildFFDBox; iChildFFDBox++) {
      string childFFDBox = "NONE";  // Nested FFD is not active
      valFfdBox[iFFDBox]->SetChildFFDBox(childFFDBox);
    }

    /*--- Read the number of the corner points ---*/

    nCornerPoints[iFFDBox] = 8;

    /*--- Read the coordinates of the corner points ---*/

    for (iCornerPoints = 0; iCornerPoints < nCornerPoints[iFFDBox]; iCornerPoints++) {
      if (nDim == 2) {
        if (polar) {
          coord[0] = config->GetCoordFFDBox(iFFDBox, 1 * 3);
          coord[1] = cos(0.1) * config->GetCoordFFDBox(iFFDBox, 1 * 3 + 1);
          coord[2] = -sin(0.1) * config->GetCoordFFDBox(iFFDBox, 1 * 3 + 1);
          valFfdBox[iFFDBox]->SetCoordCornerPoints(coord, 0);

          coord[0] = config->GetCoordFFDBox(iFFDBox, 2 * 3);
          coord[1] = cos(0.1) * config->GetCoordFFDBox(iFFDBox, 2 * 3 + 1);
          coord[2] = -sin(0.1) * config->GetCoordFFDBox(iFFDBox, 2 * 3 + 1);
          valFfdBox[iFFDBox]->SetCoordCornerPoints(coord, 1);

          coord[0] = config->GetCoordFFDBox(iFFDBox, 2 * 3);
          coord[1] = cos(0.1) * config->GetCoordFFDBox(iFFDBox, 2 * 3 + 1);
          coord[2] = sin(0.1) * config->GetCoordFFDBox(iFFDBox, 2 * 3 + 1);
          valFfdBox[iFFDBox]->SetCoordCornerPoints(coord, 2);

          coord[0] = config->GetCoordFFDBox(iFFDBox, 1 * 3);
          coord[1] = cos(0.1) * config->GetCoordFFDBox(iFFDBox, 1 * 3 + 1);
          coord[2] = sin(0.1) * config->GetCoordFFDBox(iFFDBox, 1 * 3 + 1);
          valFfdBox[iFFDBox]->SetCoordCornerPoints(coord, 3);

          coord[0] = config->GetCoordFFDBox(iFFDBox, 0 * 3);
          coord[1] = cos(0.1) * config->GetCoordFFDBox(iFFDBox, 0 * 3 + 1);
          coord[2] = -sin(0.1) * config->GetCoordFFDBox(iFFDBox, 0 * 3 + 1);
          valFfdBox[iFFDBox]->SetCoordCornerPoints(coord, 4);

          coord[0] = config->GetCoordFFDBox(iFFDBox, 3 * 3);
          coord[1] = cos(0.1) * config->GetCoordFFDBox(iFFDBox, 3 * 3 + 1);
          coord[2] = -sin(0.1) * config->GetCoordFFDBox(iFFDBox, 3 * 3 + 1);
          valFfdBox[iFFDBox]->SetCoordCornerPoints(coord, 5);

          coord[0] = config->GetCoordFFDBox(iFFDBox, 3 * 3);
          coord[1] = cos(0.1) * config->GetCoordFFDBox(iFFDBox, 3 * 3 + 1);
          coord[2] = sin(0.1) * config->GetCoordFFDBox(iFFDBox, 3 * 3 + 1);
          valFfdBox[iFFDBox]->SetCoordCornerPoints(coord, 6);

          coord[0] = config->GetCoordFFDBox(iFFDBox, 0 * 3);
          coord[1] = cos(0.1) * config->GetCoordFFDBox(iFFDBox, 0 * 3 + 1);
          coord[2] = sin(0.1) * config->GetCoordFFDBox(iFFDBox, 0 * 3 + 1);
          valFfdBox[iFFDBox]->SetCoordCornerPoints(coord, 7);

        }

        else {
          if (iCornerPoints < nCornerPoints[iFFDBox] / SU2_TYPE::Int(2)) {
            coord[0] = config->GetCoordFFDBox(iFFDBox, iCornerPoints * 3);
            coord[1] = config->GetCoordFFDBox(iFFDBox, iCornerPoints * 3 + 1);
            coord[2] = -0.5;
          } else {
            coord[0] =
                valFfdBox[iFFDBox]->GetCoordCornerPoints(0, iCornerPoints - nCornerPoints[iFFDBox] / SU2_TYPE::Int(2));
            coord[1] =
                valFfdBox[iFFDBox]->GetCoordCornerPoints(1, iCornerPoints - nCornerPoints[iFFDBox] / SU2_TYPE::Int(2));
            coord[2] = 0.5;
          }
        }

      } else {
        coord[0] = config->GetCoordFFDBox(iFFDBox, iCornerPoints * 3);
        coord[1] = config->GetCoordFFDBox(iFFDBox, iCornerPoints * 3 + 1);
        coord[2] = config->GetCoordFFDBox(iFFDBox, iCornerPoints * 3 + 2);
      }

      valFfdBox[iFFDBox]->SetCoordCornerPoints(coord, iCornerPoints);
    }

    /*--- Method to identify if there is a valFfdBox definition ---*/

    ffdBoxDefinition = false;
  }

  delete[] nCornerPoints;

  if (nFFDBox == 0) {
    SU2_MPI::Error("There is no FFD box definition. Check the config file.", CURRENT_FUNCTION);
  }
}

void CSurfaceMovement::MergeFFDInfo(CGeometry* geometry, CConfig* config) {
  /*--- Local variables needed on all processors ---*/

  unsigned long iPoint;
  unsigned short iFFDBox;

#ifndef HAVE_MPI

  /*--- In serial, the single process has access to all geometry, so simply
   load the coordinates into the data structure. ---*/

  /*--- Total number of points in each FFD box. ---*/

  for (iFFDBox = 0; iFFDBox < nFFDBox; iFFDBox++) {
    /*--- Loop over the mesh to collect the coords of the local points. ---*/

    for (iPoint = 0; iPoint < ffdBox[iFFDBox]->GetnSurfacePoint(); iPoint++) {
      /*--- Retrieve the current parametric coordinates at this node. ---*/

      globalCoordX[iFFDBox].push_back(ffdBox[iFFDBox]->GetParametricCoord(iPoint)[0]);
      globalCoordY[iFFDBox].push_back(ffdBox[iFFDBox]->GetParametricCoord(iPoint)[1]);
      globalCoordZ[iFFDBox].push_back(ffdBox[iFFDBox]->GetParametricCoord(iPoint)[2]);
      globalPoint[iFFDBox].push_back(ffdBox[iFFDBox]->GetPointIndex(iPoint));

      /*--- Marker of the boundary in the local domain. ---*/

      unsigned short markerIndex = ffdBox[iFFDBox]->GetMarkerIndex(iPoint);
      string tagBound = config->GetMarkerAllTagBound(markerIndex);

      /*--- Find the Marker of the boundary in the config file. ---*/

      unsigned short markerIndexCfgFile = config->GetMarkerCfgFileTagBound(tagBound);
      string tagBoundCfgFile = config->GetMarkerCfgFileTagBound(markerIndexCfgFile);

      /*--- Set the value of the tag at this node. ---*/

      globalTag[iFFDBox].push_back(tagBoundCfgFile);
    }
  }

#else

  /*--- MPI preprocessing ---*/

  int iProcessor, nProcessor = size;

  /*--- Local variables needed for merging the geometry with MPI. ---*/

  unsigned long jPoint, iPointLocal;
  unsigned long bufferSendNPoint[1], *bufferRecvNPoint = nullptr;
  unsigned long nLocalPoint = 0, maxLocalPoint = 0;
  unsigned long nBufferScalar = 0;

  if (rank == MASTER_NODE) bufferRecvNPoint = new unsigned long[nProcessor];

  for (iFFDBox = 0; iFFDBox < nFFDBox; iFFDBox++) {
    nLocalPoint = 0;
    for (iPoint = 0; iPoint < ffdBox[iFFDBox]->GetnSurfacePoint(); iPoint++) {
      iPointLocal = ffdBox[iFFDBox]->GetPointIndex(iPoint);

      if (iPointLocal < geometry->GetnPointDomain()) {
        nLocalPoint++;
      }
    }
    bufferSendNPoint[0] = nLocalPoint;

    /*--- Communicate the total number of nodes on this domain. ---*/

    SU2_MPI::Gather(&bufferSendNPoint, 1, MPI_UNSIGNED_LONG, bufferRecvNPoint, 1, MPI_UNSIGNED_LONG, MASTER_NODE,
                    SU2_MPI::GetComm());
    SU2_MPI::Allreduce(&nLocalPoint, &maxLocalPoint, 1, MPI_UNSIGNED_LONG, MPI_MAX, SU2_MPI::GetComm());

    nBufferScalar = maxLocalPoint;

    /*--- Send and Recv buffers. ---*/

    auto* bufferSendX = new su2double[maxLocalPoint];
    su2double* bufferRecvX = nullptr;

    auto* bufferSendY = new su2double[maxLocalPoint];
    su2double* bufferRecvY = nullptr;

    auto* bufferSendZ = new su2double[maxLocalPoint];
    su2double* bufferRecvZ = nullptr;

    auto* bufferSendPoint = new unsigned long[maxLocalPoint];
    unsigned long* bufferRecvPoint = nullptr;

    auto* bufferSendMarkerIndexCfgFile = new unsigned short[maxLocalPoint];
    unsigned short* bufferRecvMarkerIndexCfgFile = nullptr;

    /*--- Prepare the receive buffers in the master node only. ---*/

    if (rank == MASTER_NODE) {
      bufferRecvX = new su2double[nProcessor * maxLocalPoint];
      bufferRecvY = new su2double[nProcessor * maxLocalPoint];
      bufferRecvZ = new su2double[nProcessor * maxLocalPoint];
      bufferRecvPoint = new unsigned long[nProcessor * maxLocalPoint];
      bufferRecvMarkerIndexCfgFile = new unsigned short[nProcessor * maxLocalPoint];
    }

    /*--- Main communication routine. Loop over each coordinate and perform
     the MPI comm. Temporary 1-D buffers are used to send the coordinates at
     all nodes on each partition to the master node. These are then unpacked
     by the master and sorted by global index in one large n-dim. array. ---*/

    /*--- Loop over this partition to collect the coords of the local points. ---*/

    jPoint = 0;
    for (iPoint = 0; iPoint < ffdBox[iFFDBox]->GetnSurfacePoint(); iPoint++) {
      iPointLocal = ffdBox[iFFDBox]->GetPointIndex(iPoint);

      if (iPointLocal < geometry->GetnPointDomain()) {
        /*--- Load local coords into the temporary send buffer. ---*/

        bufferSendX[jPoint] = ffdBox[iFFDBox]->GetParametricCoord(iPoint)[0];
        bufferSendY[jPoint] = ffdBox[iFFDBox]->GetParametricCoord(iPoint)[1];
        bufferSendZ[jPoint] = ffdBox[iFFDBox]->GetParametricCoord(iPoint)[2];

        /*--- Store the global index for this local node. ---*/

        bufferSendPoint[jPoint] = geometry->nodes->GetGlobalIndex(ffdBox[iFFDBox]->GetPointIndex(iPoint));

        /*--- Marker of the boundary in the local domain. ---*/

        unsigned short markerIndex = ffdBox[iFFDBox]->GetMarkerIndex(iPoint);
        string tagBound = config->GetMarkerAllTagBound(markerIndex);

        /*--- Find the Marker of the boundary in the config file.---*/

        unsigned short markerIndexCfgFile = config->GetMarkerCfgFileTagBound(tagBound);
        bufferSendMarkerIndexCfgFile[jPoint] = markerIndexCfgFile;

        jPoint++;
      }
    }

    /*--- Gather the coordinate data on the master node using MPI. ---*/

    SU2_MPI::Gather(bufferSendX, nBufferScalar, MPI_DOUBLE, bufferRecvX, nBufferScalar, MPI_DOUBLE, MASTER_NODE,
                    SU2_MPI::GetComm());
    SU2_MPI::Gather(bufferSendY, nBufferScalar, MPI_DOUBLE, bufferRecvY, nBufferScalar, MPI_DOUBLE, MASTER_NODE,
                    SU2_MPI::GetComm());
    SU2_MPI::Gather(bufferSendZ, nBufferScalar, MPI_DOUBLE, bufferRecvZ, nBufferScalar, MPI_DOUBLE, MASTER_NODE,
                    SU2_MPI::GetComm());
    SU2_MPI::Gather(bufferSendPoint, nBufferScalar, MPI_UNSIGNED_LONG, bufferRecvPoint, nBufferScalar,
                    MPI_UNSIGNED_LONG, MASTER_NODE, SU2_MPI::GetComm());
    SU2_MPI::Gather(bufferSendMarkerIndexCfgFile, nBufferScalar, MPI_UNSIGNED_SHORT, bufferRecvMarkerIndexCfgFile,
                    nBufferScalar, MPI_UNSIGNED_SHORT, MASTER_NODE, SU2_MPI::GetComm());

    /*--- The master node unpacks and sorts this variable by global index ---*/

    if (rank == MASTER_NODE) {
      jPoint = 0;

      for (iProcessor = 0; iProcessor < nProcessor; iProcessor++) {
        for (iPoint = 0; iPoint < bufferRecvNPoint[iProcessor]; iPoint++) {
          /*--- Get global index, then loop over each variable and store ---*/

          globalCoordX[iFFDBox].push_back(bufferRecvX[jPoint]);
          globalCoordY[iFFDBox].push_back(bufferRecvY[jPoint]);
          globalCoordZ[iFFDBox].push_back(bufferRecvZ[jPoint]);
          globalPoint[iFFDBox].push_back(bufferRecvPoint[jPoint]);

          string tagBoundCfgFile = config->GetMarkerCfgFileTagBound(bufferRecvMarkerIndexCfgFile[jPoint]);
          globalTag[iFFDBox].push_back(tagBoundCfgFile);
          jPoint++;
        }

        /*--- Adjust jPoint to index of next proc's data in the buffers. ---*/

        jPoint = (iProcessor + 1) * nBufferScalar;
      }
    }

    /*--- Immediately release the temporary data buffers. ---*/

    delete[] bufferSendX;
    delete[] bufferSendY;
    delete[] bufferSendZ;
    delete[] bufferSendPoint;
    delete[] bufferSendMarkerIndexCfgFile;

    if (rank == MASTER_NODE) {
      delete[] bufferRecvX;
      delete[] bufferRecvY;
      delete[] bufferRecvZ;
      delete[] bufferRecvPoint;
      delete[] bufferRecvMarkerIndexCfgFile;
    }
  }

  if (rank == MASTER_NODE) {
    delete[] bufferRecvNPoint;
  }

#endif
}

void CSurfaceMovement::WriteFFDInfo(CSurfaceMovement** surfaceMovement, CGeometry**** geometry, CConfig** config) {
  unsigned short iOrder, jOrder, kOrder, iFFDBox, iCornerPoints, iParentFFDBox, iChildFFDBox, iZone;
  unsigned long iSurfacePoints;
  ofstream outputFile;
  su2double* coord;
  string textLine;

  bool polar = (config[ZONE_0]->GetFFDCoordSystem() == POLAR);

  unsigned short nDim = geometry[ZONE_0][INST_0][MESH_0]->GetnDim();

  for (iZone = 0; iZone < config[ZONE_0]->GetnZone(); iZone++) {
    /*--- Merge the parallel FFD info ---*/

    surfaceMovement[iZone]->MergeFFDInfo(geometry[iZone][INST_0][MESH_0], config[iZone]);

    if (iZone > 0) {
      /* --- Merge the per-zone FFD info from the other zones into ZONE_0 ---*/

      for (iFFDBox = 0; iFFDBox < nFFDBox; iFFDBox++) {
        surfaceMovement[ZONE_0]->globalCoordX[iFFDBox].insert(surfaceMovement[ZONE_0]->globalCoordX[iFFDBox].end(),
                                                              surfaceMovement[iZone]->globalCoordX[iFFDBox].begin(),
                                                              surfaceMovement[iZone]->globalCoordX[iFFDBox].end());
        surfaceMovement[ZONE_0]->globalCoordY[iFFDBox].insert(surfaceMovement[ZONE_0]->globalCoordY[iFFDBox].end(),
                                                              surfaceMovement[iZone]->globalCoordY[iFFDBox].begin(),
                                                              surfaceMovement[iZone]->globalCoordY[iFFDBox].end());
        surfaceMovement[ZONE_0]->globalCoordZ[iFFDBox].insert(surfaceMovement[ZONE_0]->globalCoordZ[iFFDBox].end(),
                                                              surfaceMovement[iZone]->globalCoordZ[iFFDBox].begin(),
                                                              surfaceMovement[iZone]->globalCoordZ[iFFDBox].end());
        surfaceMovement[ZONE_0]->globalTag[iFFDBox].insert(surfaceMovement[ZONE_0]->globalTag[iFFDBox].end(),
                                                           surfaceMovement[iZone]->globalTag[iFFDBox].begin(),
                                                           surfaceMovement[iZone]->globalTag[iFFDBox].end());
        surfaceMovement[ZONE_0]->globalPoint[iFFDBox].insert(surfaceMovement[ZONE_0]->globalPoint[iFFDBox].end(),
                                                             surfaceMovement[iZone]->globalPoint[iFFDBox].begin(),
                                                             surfaceMovement[iZone]->globalPoint[iFFDBox].end());
      }
    }
  }

  /*--- Attach to the mesh file the FFD information (all information is in ZONE_0) ---*/

  if (rank == MASTER_NODE) {
    /*--- Read the name of the output file ---*/

    auto str = config[ZONE_0]->GetMeshOutFileName() + config[ZONE_0]->GetMeshOutFileExtension();

    outputFile.precision(15);
    outputFile.open(str, ios::out | ios::app);

    if (nFFDBox != 0) {
      outputFile << "FFD_NBOX= " << nFFDBox << endl;
      outputFile << "FFD_NLEVEL= " << nLevel << endl;
    }

    for (iFFDBox = 0; iFFDBox < nFFDBox; iFFDBox++) {
      outputFile << "FFD_TAG= " << ffdBox[iFFDBox]->GetTag() << endl;
      outputFile << "FFD_LEVEL= " << ffdBox[iFFDBox]->GetLevel() << endl;

      outputFile << "FFD_DEGREE_I= " << ffdBox[iFFDBox]->GetlOrder() - 1 << endl;
      if (polar)
        outputFile << "FFD_DEGREE_J= " << ffdBox[iFFDBox]->GetnOrder() - 1 << endl;
      else
        outputFile << "FFD_DEGREE_J= " << ffdBox[iFFDBox]->GetmOrder() - 1 << endl;
      if (nDim == 3) outputFile << "FFD_DEGREE_K= " << ffdBox[iFFDBox]->GetnOrder() - 1 << endl;
      if (config[ZONE_0]->GetFFDBlending() == BSPLINE_UNIFORM) {
        outputFile << "FFD_BLENDING= BSPLINE_UNIFORM" << endl;
        outputFile << "BSPLINE_ORDER_I= " << ffdBox[iFFDBox]->blendingFunction[0]->GetOrder() << endl;
        if (polar)
          outputFile << "BSPLINE_ORDER_J= " << ffdBox[iFFDBox]->blendingFunction[2]->GetOrder() << endl;
        else
          outputFile << "BSPLINE_ORDER_J= " << ffdBox[iFFDBox]->blendingFunction[1]->GetOrder() << endl;
        if (nDim == 3) outputFile << "BSPLINE_ORDER_K= " << ffdBox[iFFDBox]->blendingFunction[2]->GetOrder() << endl;
      }
      if (config[ZONE_0]->GetFFDBlending() == BEZIER) {
        outputFile << "FFD_BLENDING= BEZIER" << endl;
      }

      outputFile << "FFD_PARENTS= " << ffdBox[iFFDBox]->GetnParentFFDBox() << endl;
      for (iParentFFDBox = 0; iParentFFDBox < ffdBox[iFFDBox]->GetnParentFFDBox(); iParentFFDBox++)
        outputFile << ffdBox[iFFDBox]->GetParentFFDBoxTag(iParentFFDBox) << endl;
      outputFile << "FFD_CHILDREN= " << ffdBox[iFFDBox]->GetnChildFFDBox() << endl;
      for (iChildFFDBox = 0; iChildFFDBox < ffdBox[iFFDBox]->GetnChildFFDBox(); iChildFFDBox++)
        outputFile << ffdBox[iFFDBox]->GetChildFFDBoxTag(iChildFFDBox) << endl;

      if (nDim == 2) {
        outputFile << "FFD_CORNER_POINTS= " << ffdBox[iFFDBox]->GetnCornerPoints() / SU2_TYPE::Int(2) << endl;
        if (polar) {
          coord = ffdBox[iFFDBox]->GetCoordCornerPoints(4);
          outputFile << coord[0] << "\t" << sqrt(coord[1] * coord[1] + coord[2] * coord[2]) << endl;

          coord = ffdBox[iFFDBox]->GetCoordCornerPoints(0);
          outputFile << coord[0] << "\t" << sqrt(coord[1] * coord[1] + coord[2] * coord[2]) << endl;

          coord = ffdBox[iFFDBox]->GetCoordCornerPoints(1);
          outputFile << coord[0] << "\t" << sqrt(coord[1] * coord[1] + coord[2] * coord[2]) << endl;

          coord = ffdBox[iFFDBox]->GetCoordCornerPoints(5);
          outputFile << coord[0] << "\t" << sqrt(coord[1] * coord[1] + coord[2] * coord[2]) << endl;
        } else {
          for (iCornerPoints = 0; iCornerPoints < ffdBox[iFFDBox]->GetnCornerPoints() / SU2_TYPE::Int(2);
               iCornerPoints++) {
            coord = ffdBox[iFFDBox]->GetCoordCornerPoints(iCornerPoints);
            outputFile << coord[0] << "\t" << coord[1] << endl;
          }
        }
      } else {
        outputFile << "FFD_CORNER_POINTS= " << ffdBox[iFFDBox]->GetnCornerPoints() << endl;
        for (iCornerPoints = 0; iCornerPoints < ffdBox[iFFDBox]->GetnCornerPoints(); iCornerPoints++) {
          coord = ffdBox[iFFDBox]->GetCoordCornerPoints(iCornerPoints);
          outputFile << coord[0] << "\t" << coord[1] << "\t" << coord[2] << endl;
        }
      }

      /*--- Writing control points ---*/

      if (ffdBox[iFFDBox]->GetnControlPoints() == 0) {
        outputFile << "FFD_CONTROL_POINTS= 0" << endl;
      } else {
        outputFile << "FFD_CONTROL_POINTS= " << ffdBox[iFFDBox]->GetnControlPoints() << endl;
        for (iOrder = 0; iOrder < ffdBox[iFFDBox]->GetlOrder(); iOrder++)
          for (jOrder = 0; jOrder < ffdBox[iFFDBox]->GetmOrder(); jOrder++)
            for (kOrder = 0; kOrder < ffdBox[iFFDBox]->GetnOrder(); kOrder++) {
              coord = ffdBox[iFFDBox]->GetCoordControlPoints(iOrder, jOrder, kOrder);
              outputFile << iOrder << "\t" << jOrder << "\t" << kOrder << "\t" << coord[0] << "\t" << coord[1] << "\t"
                         << coord[2] << endl;
            }
      }

      /*--- Writing surface points ---*/

      if (ffdBox[iFFDBox]->GetnControlPoints() == 0) {
        outputFile << "FFD_SURFACE_POINTS= 0" << endl;
      } else {
        outputFile << "FFD_SURFACE_POINTS= " << globalTag[iFFDBox].size() << endl;

        for (iSurfacePoints = 0; iSurfacePoints < globalTag[iFFDBox].size(); iSurfacePoints++) {
          outputFile << scientific << globalTag[iFFDBox][iSurfacePoints] << "\t" << globalPoint[iFFDBox][iSurfacePoints]
                     << "\t" << globalCoordX[iFFDBox][iSurfacePoints] << "\t" << globalCoordY[iFFDBox][iSurfacePoints]
                     << "\t" << globalCoordZ[iFFDBox][iSurfacePoints] << endl;
        }
      }
    }

    outputFile.close();
  }
}

unsigned long CSurfaceMovement::CalculateJacobianDeterminant(CGeometry* geometry, CConfig* config,
                                                             CFreeFormDefBox* valFfdBox) const {
  unsigned long iSurfacePoints;
  unsigned short iMarker;
  unsigned long negativeDeterminants = 0;

  /*--- Loop over the surface points ---*/
  for (iSurfacePoints = 0; iSurfacePoints < valFfdBox->GetnSurfacePoint(); iSurfacePoints++) {
    /*--- Get the marker of the surface point ---*/
    iMarker = valFfdBox->GetMarkerIndex(iSurfacePoints);

    if (config->GetMarkerAllDV(iMarker) == YES) {
      const auto paramCoord = valFfdBox->GetParametricCoord(iSurfacePoints);

      /*--- Calculate partial derivatives ---*/
      unsigned short iDegree, jDegree, kDegree;
      su2double ba, bb, bc, baDer, bbDer, bcDer;
      su2double determinant, dDu[3] = {0.0}, dDv[3] = {0.0}, dDw[3] = {0.0};

      for (iDegree = 0; iDegree <= valFfdBox->lDegree; iDegree++) {
        ba = valFfdBox->blendingFunction[0]->GetBasis(iDegree, paramCoord[0]);
        baDer = valFfdBox->blendingFunction[0]->GetDerivative(iDegree, paramCoord[0], 1);

        for (jDegree = 0; jDegree <= valFfdBox->mDegree; jDegree++) {
          bb = valFfdBox->blendingFunction[1]->GetBasis(jDegree, paramCoord[1]);
          bbDer = valFfdBox->blendingFunction[1]->GetDerivative(jDegree, paramCoord[1], 1);

          for (kDegree = 0; kDegree <= valFfdBox->nDegree; kDegree++) {
            bc = valFfdBox->blendingFunction[2]->GetBasis(kDegree, paramCoord[2]);
            bcDer = valFfdBox->blendingFunction[2]->GetDerivative(kDegree, paramCoord[2], 1);

            for (int i = 0; i < 3; ++i) {
              dDu[i] += baDer * bb * bc * valFfdBox->coordControlPoints[iDegree][jDegree][kDegree][i];
              dDv[i] += ba * bbDer * bc * valFfdBox->coordControlPoints[iDegree][jDegree][kDegree][i];
              dDw[i] += ba * bb * bcDer * valFfdBox->coordControlPoints[iDegree][jDegree][kDegree][i];
            }
          }
        }
      }

      /*--- Calculate determinant ---*/
      determinant = dDu[0] * (dDv[1] * dDw[2] - dDv[2] * dDw[1]) - dDv[0] * (dDu[1] * dDw[2] - dDu[2] * dDw[1]) +
                    dDw[0] * (dDu[1] * dDv[2] - dDu[2] * dDv[1]);

      if (determinant < 0) {
        negativeDeterminants++;
      }
    }
  }

  unsigned long tmp = negativeDeterminants;
  SU2_MPI::Allreduce(&tmp, &negativeDeterminants, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());

  return negativeDeterminants;
}
