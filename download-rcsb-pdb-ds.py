import requests
import json
import csv
import time

# RCSB PDB Search API v2 endpoint
search_url = "https://search.rcsb.org/rcsbsearch/v2/query"

# Define your search query correctly for API v2
query = {
    "query": {
        "type": "group",
        "logical_operator": "and",
        "nodes": [
            {
                "type": "terminal",
                "service": "text",
                "parameters": {
                    "attribute": "rcsb_entry_info.resolution_combined",
                    "operator": "less_or_equal",
                    "value": 2.0
                }
            },
            {
                "type": "terminal",
                "service": "text",
                "parameters": {
                    "attribute": "exptl.method",
                    "operator": "exact_match",
                    "value": "X-RAY DIFFRACTION"
                }
            },
            {
                "type": "terminal",
                "service": "text",
                "parameters": {
                    "attribute": "rcsb_entry_info.selected_polymer_entity_types",
                    "operator": "exact_match",
                    "value": "Protein"
                }
            }
        ]
    },
    "return_type": "entry",
    "request_options": {
        "paginate": {
            "start": 0,
            "rows": 50  # Start with 50 to test, increase later
        }
    }
}

# Execute search
print("Searching RCSB PDB...")
try:
    response = requests.post(
        search_url, 
        json=query,
        headers={"Content-Type": "application/json"}
    )
    
    # Debug: Print response status and first 200 chars
    print(f"Status Code: {response.status_code}")
    print(f"Response text (first 300 chars): {response.text[:300]}")
    
    if response.status_code != 200:
        print(f"Error response: {response.text}")
        exit(1)
        
    result = response.json()
    print(f"Keys in result: {result.keys()}")
    
    # The result structure for API v2
    pdb_ids = result.get("result_set", [])
    total_count = result.get("total_count", 0)
    
    print(f"Total matching structures: {total_count}")
    print(f"Returned in this batch: {len(pdb_ids)}")
    
    if len(pdb_ids) > 0:
        print(f"Sample PDB IDs: {pdb_ids[:5]}")
    else:
        print("No results found. Let me try an alternative query format...")
        
        # Alternative: Try simpler query
        simple_query = {
            "query": {
                "type": "terminal",
                "service": "text",
                "parameters": {
                    "attribute": "rcsb_entry_info.resolution_combined",
                    "operator": "less_or_equal",
                    "value": 2.0
                }
            },
            "return_type": "entry",
            "request_options": {
                "paginate": {
                    "start": 0,
                    "rows": 10
                }
            }
        }
        
        response2 = requests.post(
            search_url,
            json=simple_query,
            headers={"Content-Type": "application/json"}
        )
        
        print(f"\nSimple query status: {response2.status_code}")
        result2 = response2.json()
        print(f"Simple query result keys: {result2.keys()}")
        if "result_set" in result2:
            print(f"Simple query returned: {len(result2['result_set'])} results")
            pdb_ids = result2["result_set"]
            
except Exception as e:
    print(f"Error: {e}")
    print("\nTrying direct API test...")
    
    # Test with curl-equivalent to debug
    test_response = requests.get("https://search.rcsb.org/rcsbsearch/v2/query")
    print(f"API base response: {test_response.status_code}")

# If we got results, proceed with fetching details
if pdb_ids:
    # For testing, just get 5 structures first
    test_ids = pdb_ids[:5]
    print(f"\nFetching details for: {test_ids}")
    
    # Test GraphQL endpoint
    graphql_url = "https://data.rcsb.org/graphql"
    
    simple_gql = """
    query($id: String!) {
        entry(entry_id: $id) {
            rcsb_id
            rcsb_entry_info {
                resolution_combined
                molecular_weight
            }
            exptl {
                method
            }
            refine {
                ls_d_res_high
                ls_R_factor_R_work
            }
        }
    }
    """
    
    for pid in test_ids:
        response = requests.post(
            graphql_url,
            json={"query": simple_gql, "variables": {"id": pid}}
        )
        if response.status_code == 200:
            data = response.json()
            print(f"\n✓ {pid}: {json.dumps(data, indent=2)[:500]}")
        else:
            print(f"✗ {pid}: Status {response.status_code}")
        time.sleep(0.3)

print("\n✅ Test complete. Check the output above to verify the API connection works.")