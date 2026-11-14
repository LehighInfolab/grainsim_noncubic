#pragma once

#include <unordered_map>
#include <unordered_set>
#include <list>
#include <vector>

#include "types.h"
#include "config.h"

#pragma pack(push, 1)
struct boundary_t
{
	spin_t a_spin, b_spin;

	bool transformed = false;
	std::unordered_set<size_t> boundary_voxel_indices;

	// Sweeping mechanism.
	size_t previous_surface_area = 0;
	int potential_energy = 0;

	// Stores the adjacent boundaries and the number of voxels that they share.
	std::unordered_map<boundary_t *, long> junctions;
	void incr_junction(boundary_t *b)
	{
		junctions[b] += 1;
	}
	void decr_junction(boundary_t *b)
	{
		junctions[b] -= 1;
	}

	size_t area()
	{
		return boundary_voxel_indices.size();
	}
};
#pragma pack(pop)

struct boundary_tracker_t
{
	// The boundary map is actually a map of maps. When trying to find the boundary object for
	// the boundary between two grains, the root map takes the smaller spin of the two as the key,
	// and the child map takes the larger spin of the two as the key. (e.g. if trying to find the boundary
	// between grains 5 and 10, we would do it via "boundary_map.at(5).at(10)" ). This ordering prevents
	// redundancies.

	std::unordered_map<spin_t, std::unordered_map<spin_t, boundary_t *> > boundary_map;
	size_t transformed_boundary_count = 0, total_boundary_count = 0;

	// track area change for sweeping mechanism
	bool track_area_changes = false;
	std::vector<boundary_t *> changed_boundaries;

	// track zero area boundaries during the flip
	std::vector<boundary_t *> empty_boundaries;
	std::vector<boundary_t *> retired_boundaries;	// boundaries removed during the flip

	// Find the boundary between two grains, or create it if it does not yet exist.
	boundary_t *find_or_create_boundary(spin_t a, spin_t b)
	{
		boundary_t *output = boundary_map[a < b ? a : b][a < b ? b : a];
		if (!output)
		{
			output = new boundary_t();
			output->a_spin = a;
			output->b_spin = b;
			boundary_map[a < b ? a : b][a < b ? b : a] = output;
			++total_boundary_count;
		}
		return output;
	}

	// Read only find boundary bwteen two grains, return nullptr if boundary does not exist.
	boundary_t *find_boundary(spin_t a, spin_t b) const
	{
		spin_t lo = std::min(a, b), hi = std::max(a,b);
		auto sm = boundary_map.find(lo);
		if (sm == boundary_map.end()) {return nullptr;}
		auto lg = sm->second.find(hi);
		return lg == sm->second.end() ? nullptr : lg->second;
	}

	// Forcefully delete the boundary between two grains.
	void delete_boundary(spin_t a, spin_t b)
	{
		std::unordered_map<spin_t, boundary_t *> *sm_bucket = &boundary_map.at(a < b ? a : b);

		boundary_t *boundary = sm_bucket->at(a < b ? b : a);
		sm_bucket->erase(a < b ? b : a);

		if (boundary->transformed)
		{
			--transformed_boundary_count;
		}
		if (sm_bucket->size() == 0)
		{
			boundary_map.erase(a < b ? a : b);
		}

		--total_boundary_count;

		// just give potential energy to a random boundary...
		if (boundary->junctions.size() > 0)
		{
			boundary_t *transfer_boundary = nullptr;
			for (auto junc_iter = boundary->junctions.begin(); junc_iter != boundary->junctions.end(); ++junc_iter)
			{
				if (junc_iter->first->transformed)
				{
					if (junc_iter->first->potential_energy > 0)
					{
						transfer_boundary = junc_iter->first;
						break;
					}
					else if (transfer_boundary == nullptr)
					{
						transfer_boundary = junc_iter->first;
					}
				}
			}
			if (transfer_boundary == nullptr) transfer_boundary = boundary->junctions.begin()->first;
			transfer_boundary->potential_energy += boundary->potential_energy;
		}

		delete boundary;
	}

	// Check if the boundary between two grains is transformed.
	bool is_transformed(spin_t a, spin_t b)
	{
		return find_or_create_boundary(a, b)->transformed;
	}

	// read only version to check if the boundary between two grains is transformed
	bool is_transformed_readonly(spin_t a, spin_t b) const
	{
		boundary_t *boundary = find_boundary(a, b);
		return boundary && boundary->transformed;
	}

	// Add a voxel to a boundary and update that boundary's junctions.
	void add_to_boundary(spin_t a, spin_t b, size_t index, spin_t *voxel_neighbor_spins)
	{
		boundary_t *boundary = find_or_create_boundary(a, b);
		boundary->boundary_voxel_indices.insert(index);

		for (char i = 0; i < NEIGH_COUNT; ++i)
		{
			if (voxel_neighbor_spins[i] != 0 && voxel_neighbor_spins[i] != a && voxel_neighbor_spins[i] != b)
			{
				boundary->incr_junction(find_or_create_boundary(a, voxel_neighbor_spins[i])); // assume that spin "a" is the root voxel
			}
		}
		// update area
		if (track_area_changes && boundary->transformed) changed_boundaries.push_back(boundary);
	}
	// Remove a voxel from a boundary and update that boundary's junctions.
	void remove_from_boundary(spin_t a, spin_t b, size_t index, spin_t *voxel_neighbor_spins)
	{
		boundary_t *boundary = find_or_create_boundary(a, b);
		boundary->boundary_voxel_indices.erase(index);
		if(boundary->area() == 0) empty_boundaries.push_back(boundary);

		for (char i = 0; i < NEIGH_COUNT; ++i)
		{
			if (voxel_neighbor_spins[i] != 0 && voxel_neighbor_spins[i] != a && voxel_neighbor_spins[i] != b)
			{
				boundary->decr_junction(find_or_create_boundary(a, voxel_neighbor_spins[i])); // assume that spin "a" is the root grain
			}
		}
		if (track_area_changes && boundary->transformed) changed_boundaries.push_back(boundary);
	}

	// Mark a boundary as transformed.
	void mark_transformed(boundary_t *boundary)
	{
		if (boundary->transformed) return;

		boundary->transformed = true;
		++transformed_boundary_count;
	}

	// // helper function to transfer remaining energies to neighbor boundary
	// // follows the delete_boundary()'s logic
	void  transfer_potential_energy(boundary_t *boundary)
	{
		if (boundary->potential_energy <= 0) return;
		
		boundary_t *transfer_boundary = nullptr, *fallback = nullptr;
		// find a random neighbor in junction list
		for(auto junc_iter = boundary->junctions.begin(); junc_iter != boundary->junctions.end(); ++junc_iter)
		{
			boundary_t *junc_boundary = junc_iter->first;

			// skip empty neighbor
			if(junc_iter->second <= 0 || junc_boundary->area() ==0) continue;

			if (fallback == nullptr) fallback = junc_boundary;
			if (junc_boundary->transformed) 
			{
				if(junc_boundary->potential_energy >0)
				{
					transfer_boundary = junc_boundary;
					break;
				}
				else if( transfer_boundary == nullptr)
				{
					transfer_boundary = junc_boundary;
				}
			}
		}

		if (transfer_boundary == nullptr) transfer_boundary = fallback;
		if (transfer_boundary != nullptr) transfer_boundary->potential_energy +=boundary->potential_energy;
		
		// clear current boundary's energy
		boundary->potential_energy =0;
	}

	// remove boundaries vanished during the flip
	void remove_empty_boundaries()
	{
		for(size_t i =0; i < empty_boundaries.size(); i++)
		{
			boundary_t *boundary = empty_boundaries[i];
			spin_t a = boundary->a_spin, b = boundary->b_spin;

			if (boundary->area() != 0 || find_boundary(a, b) != boundary) continue;
			transfer_potential_energy(boundary);

			// same logic as delete_boundary() but not freee the object
			std::unordered_map<spin_t, boundary_t *> *sm_bucket = &boundary_map.at(a < b ? a:b);
			sm_bucket->erase(a<b?b:a);
			if (sm_bucket->size() == 0) boundary_map.erase(a < b ? a : b);

			if(boundary->transformed) {
				--transformed_boundary_count;
			}
			--total_boundary_count;

			retired_boundaries.push_back(boundary);
		}
		empty_boundaries.clear();
	}

	// Delete all invalid boundaries from the boundary map and remove all invalid junctions.
	void remove_bad_boundaries()
	{
		// remove pending retired boundaries
		remove_empty_boundaries();
		std::list<boundary_t *> delete_list;

		for (auto sm_iter = boundary_map.begin(); sm_iter != boundary_map.end(); ++sm_iter)
		{
			for (auto lg_iter = sm_iter->second.begin(); lg_iter != sm_iter->second.end(); ++lg_iter)
			{
				boundary_t *boundary = lg_iter->second;
				if (boundary->area() == 0)
				{
					delete_list.push_back(boundary);
				}

				std::list<boundary_t *> remove_from_junctions_list;
				for (auto junc_iter = boundary->junctions.begin(); junc_iter != boundary->junctions.end(); ++junc_iter)
				{
					boundary_t *jbound = junc_iter->first;
					if (jbound->area() == 0 || junc_iter->second <= 0)
					{
						remove_from_junctions_list.push_back(jbound);
					}
				}

				for (auto rm_junc_iter = remove_from_junctions_list.begin(); rm_junc_iter != remove_from_junctions_list.end(); ++rm_junc_iter)
				{
					boundary->junctions.erase(*rm_junc_iter);
				}
			}
		}

		for (auto delete_iter = delete_list.begin(); delete_iter != delete_list.end(); ++delete_iter)
		{
			delete_boundary((*delete_iter)->a_spin, (*delete_iter)->b_spin);
		}

		// free retried boundaries
		for (size_t i = 0; i<retired_boundaries.size(); ++i)
		{ 
			delete retired_boundaries[i];
		}
		retired_boundaries.clear();
	}

	// Velocity tracking.
	std::unordered_map<spin_t, std::unordered_map<spin_t, std::pair<int, int> > > velocity_tracker;
	// dict( small_spin, dict( large_spin, { sm->lg, lg->sm } ) )
	void reset_flip_tracker()
	{
		velocity_tracker.clear();
	}
	void track_flip(spin_t old_spin, spin_t new_spin)
	{
		if(old_spin < new_spin)
		{
			velocity_tracker[old_spin][new_spin].first += 1;
		}
		else if(new_spin < old_spin)
		{
			velocity_tracker[new_spin][old_spin].second += 1;
		}
	}
};