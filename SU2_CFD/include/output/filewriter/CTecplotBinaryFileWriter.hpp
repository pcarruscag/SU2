/*!
 * \file CTecplotBinaryFileWriter.hpp
 * \brief Headers fo the tecplot binary writer class.
 * \author T. Albring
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

#pragma once

#include <assert.h>
#include <cstdint>

#include "CFileWriter.hpp"


class CTecplotBinaryFileWriter final: public CFileWriter{

  unsigned long timeIter;  //!< Current value of the time iteration
  su2double timeStep;       //!< Current value of the time step

public:

  /*!
   * \brief File extension
   */
  const static string FILE_EXT;

  /*!
   * \brief Construct a file writer using field names and the data sorter.
   * \param[in] valDataSorter - The parallel sorted data to write
   * \param[in] valTimeIter - The current time iteration
   * \param[in] valTimeStep - The current physical time step value
   */
  CTecplotBinaryFileWriter(CParallelDataSorter* valDataSorter,
                           unsigned long valTimeIter, su2double valTimeStep);

  /*!
   * \brief Destructor
   */
  ~CTecplotBinaryFileWriter() override;

  /*!
   * \brief Write sorted data to file in tecplot binary file format
   * \param[in] filename - The name of the file
   */
  void WriteData(string filename) override ;

  /*!
   * \brief Calculate the partitioning of nodes to determine:
   * (a) For a given global node number, to which partition does it belong and what is its local node number; and
   * (b) How many nodes are held by each partition.
   */
  class NodePartitioner {
  public:
    /*!
     * \param[in] globalNumNodes - The total number of nodes being output
     * \param[in] numRanks - The number of MPI ranks involved in the output
     */
    NodePartitioner(unsigned long globalNumNodes, int numRanks)
      : mNumRanks(numRanks) {
      /* rank i has (1-based) global nodes m_node_range[i] + 1 through m_node_range[i + 1] */
      unsigned long nodesPerRank = globalNumNodes / numRanks;
      unsigned long numExtraNodes = globalNumNodes - nodesPerRank * numRanks;
      mNodeRange.resize(numRanks + 1);
      mNodeRange[0] = 0;
      for (int ii = 1; ii <= numRanks; ii++) {
        mNodeRange[ii] = mNodeRange[ii - 1] + nodesPerRank;
        if (numExtraNodes > 0) {
          ++mNodeRange[ii];
          --numExtraNodes;
        }
      }
      assert(m_node_range[numRanks] == globalNumNodes);
    }

    /*!
     * \brief Determine the MPI rank that owns a global node number and its corresponding local node number.
     * \param globalNodeNumber[in] - The global node number; global node numbers are sequential across all MPI ranks.
     * \param owningRank[out] - The MPI rank that owns (will output) the global node
     * \param nodeNumber[out] - The rank-local node number for the given global node number
     */
    void GetOwningRankAndNodeNumber(unsigned long globalNodeNumber, int &owningRank, unsigned long &nodeNumber)
    {
      owningRank = static_cast<int>(globalNodeNumber / mNodeRange[1]);
      if (owningRank >= mNumRanks)
        owningRank = mNumRanks - 1;
      while(globalNodeNumber > mNodeRange[owningRank + 1])
        ++owningRank;
      while(globalNodeNumber <= mNodeRange[owningRank])
        --owningRank;
      nodeNumber = globalNodeNumber - mNodeRange[owningRank];
    }

    /*!
     * \brief Determine the number of nodes to be output by a particular rank
     * \param whichRank[in] - The MPI rank
     * \ret - The number of nodes that will be output by the give MPI rank.
     */
    int64_t GetRankNumNodes(int whichRank)
    {
      return static_cast<int64_t>(mNodeRange[whichRank + 1] - mNodeRange[whichRank]);
    }

  private:
    int mNumRanks;
    vector<unsigned long> mNodeRange;
  };

  int64_t GetHaloNodeNumber(unsigned long globalNodeNumber, unsigned long lastLocalNode, vector<unsigned long> const &haloNodeList);

};

