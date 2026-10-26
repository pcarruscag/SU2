/*!
 * \file CMultiGridQueue.cpp
 * \brief Implementation of the multigrid queue class for the FVM solver.
 * \author F. Palacios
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

#include "../../include/geometry/CMultiGridQueue.hpp"
#include <numeric>

CMultiGridQueue::CMultiGridQueue(unsigned long npoint) : priority(npoint, 0), rightCV(npoint, true), nPoint(npoint) {
  /*--- Queue initialization with all the points in the fine grid. ---*/
  queueCV.emplace_back(nPoint);
}

void CMultiGridQueue::ThrowPointNotInListError(unsigned long iPoint) const {
  char buf[200];
  SPRINTF(buf, "The CV %lu is not in the priority list.", iPoint);
  SU2_MPI::Error(string(buf), CURRENT_FUNCTION);
}

void CMultiGridQueue::AddCV(unsigned long newPoint, short numberNeighbors) {
  const short maxNeighbors = queueCV.size() - 1;

  /*--- Basic check ---*/
  if (newPoint >= nPoint) {
    SU2_MPI::Error("The index of the CV is greater than the size of the priority list.", CURRENT_FUNCTION);
  }

  /*--- Resize the list ---*/
  if (numberNeighbors > maxNeighbors) {
    const size_t newSize = numberNeighbors + 1;
    if (queueCV.capacity() < newSize) queueCV.reserve(2 * newSize);
    queueCV.resize(newSize);
  }

  /*--- Find the point in the queue ---*/
  const bool inQueue = (priority[newPoint] == numberNeighbors);

  if (!inQueue) {
    /*--- Add the control volume, and update the priority list ---*/
    queueCV[numberNeighbors].push_back(newPoint);
    priority[newPoint] = numberNeighbors;
  }
}

void CMultiGridQueue::RemoveCV(unsigned long removePoint) {
  /*--- Basic check ---*/
  if (removePoint >= nPoint) {
    SU2_MPI::Error("The index of the CV is greater than the size of the priority list.", CURRENT_FUNCTION);
  }

  /*--- Find priority of the Control Volume. ---*/
  const auto numberNeighbors = priority[removePoint];
  if (numberNeighbors == -1) ThrowPointNotInListError(removePoint);
  priority[removePoint] = -1;

  /*--- Find the point in the queue, if the queue is not changed we can exit. ---*/
  if (!queueCV[numberNeighbors].FindAndErase(removePoint)) return;

  /*--- Check that the size of the queue is the right one. ---*/
  /*--- Resize the queue, leaving at least one element in it. ---*/
  auto sizeQueueCV = queueCV.size();

  while (sizeQueueCV > 0) {
    if (!queueCV[--sizeQueueCV].empty()) break;
  }
  queueCV.resize(sizeQueueCV + 1);
}

void CMultiGridQueue::MoveCV(unsigned long movePoint, short numberNeighbors) {
  rightCV[movePoint] = (numberNeighbors >= 0);
  numberNeighbors = max<short>(numberNeighbors, 0);

  /*--- Remove the control volume ---*/
  RemoveCV(movePoint);

  /*--- Add a new control volume ---*/
  AddCV(movePoint, numberNeighbors);
}

void CMultiGridQueue::IncrPriorityCV(unsigned long incrPoint) {
  /*--- Find the priority list ---*/
  const short numberNeighbors = priority[incrPoint];

  /*--- Remove the control volume ---*/
  RemoveCV(incrPoint);

  /*--- Increase the priority ---*/
  AddCV(incrPoint, numberNeighbors + 1);
}

void CMultiGridQueue::RedPriorityCV(unsigned long redPoint) {
  /*--- Find the priority list ---*/
  const short numberNeighbors = priority[redPoint];
  if (numberNeighbors == 0) return;

  /*--- Remove the control volume ---*/
  RemoveCV(redPoint);

  /*--- Decrease the priority ---*/
  AddCV(redPoint, numberNeighbors - 1);
}

void CMultiGridQueue::VisualizeQueue() const {
  cout << endl;
  unsigned short iQ = 0;
  for (const auto& q : queueCV) {
    cout << "Number of neighbors " << iQ << ": ";
    for (auto iPoint : q)
      if (iPoint != QueueType::ERASED_VALUE) cout << iPoint << " ";
    cout << endl;
    iQ++;
  }
}

void CMultiGridQueue::VisualizePriority() const {
  for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) {
    cout << "Control Volume: " << iPoint << " Priority: " << priority[iPoint] << endl;
  }
}

bool CMultiGridQueue::EmptyQueue() const {
  /*--- In case there is only the no agglomerated elements (size 1), check
   *    if they can be agglomerated or if we have already finished. ---*/

  if (queueCV.size() == 1) {
    for (auto iPoint : queueCV[0])
      if ((iPoint != QueueType::ERASED_VALUE) && rightCV[iPoint]) return false;
  } else {
    for (size_t iQ = 1; iQ < queueCV.size(); ++iQ)
      if (!queueCV[iQ].empty()) return false;
  }
  return true;
}

unsigned long CMultiGridQueue::TotalCV() const {
  unsigned long totalCV = 0;
  for (const auto& q : queueCV) totalCV += q.size();
  return totalCV;
}

void CMultiGridQueue::Update(unsigned long updatePoint, CGeometry* fineGrid) {
  RemoveCV(updatePoint);

  for (auto jPoint : fineGrid->nodes->GetPoints(updatePoint))
    if (!fineGrid->nodes->GetAgglomerate(jPoint)) IncrPriorityCV(jPoint);
}
