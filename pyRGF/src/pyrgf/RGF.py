from types import MappingProxyType
import json
from pathlib import Path
from jsonschema import validate


with open("RGF.json") as f:
    schema = json.load(f)


class interaction:
    def __init__(self, source_edge,target_edge,target):
        self.interaction_type = self.compute_type(source_edge,target_edge)
        self.target = target
        self.target_edge = target_edge

    def compute_type(self,source_edge,target_edge):
        pass
    
    def to_dict(self):
        return {"target_id":self.target,"target_edge":self.target_edge}

    def __repr__(self):
        return f"{self.target_edge} of {self.target} as {self.interaction_type}"

class node:
    def __init__(self,id:int):
        self._id: int = id
    @property
    def id(self):
        return self._id



interactions_faces = ["5p","3p","Watson","Hoogsteen","Sugar","5p-stack","3p-stack"]


class Nucleotide_node(node):
    def __init__(self, id, base):
        super().__init__(id)
        
        self._connections: dict[str,interaction|None] = {}
        for face in interactions_faces:
            self._connections[face] = None
        self._base = base
    
    @classmethod
    def dict_to_node(self,line:dict):
        node = Nucleotide_node(line["id"],line["base"])
        
        for face in interactions_faces:
            face_interaction = line["connections"].get(face)
            if face_interaction is not None:
                node.add_interaction(face,interaction(face,face_interaction["target_edge"],face_interaction["target_id"]))
        
        return node
    @property
    def base(self):
        return self._base
    @property
    def connections(self):
        return self._connections
    @property
    def next_id(self):
        if self._connections["3p"] is None:
            return None
        return self._connections["3p"].target
    @property
    def prev_id(self):
        if self._connections["5p"] is None:
            return None
        return self._connections["5p"].target
    def to_dict(self):
        output = {"id":self._id,"base":self.base,"connections":{}}
        for connection in self._connections:
            own_connection = self._connections[connection]
            if own_connection is not None:
                output["connections"][connection] = own_connection .to_dict()
        return output


    def add_interaction(self,face,interaction):
        if self._connections[face] is not None:
            raise KeyError("connection already connected to a partner")
        self._connections[face] = interaction
        pass

    def __repr__(self):
        return f"{self.base}"

class motif(node):
    def __init__(self,name,id):
        super().__init__(id)
        self.name = name
        self.children = []
    
    def add_children(self,children:list):
        pass
    
    @classmethod
    def dict_to_node(self,line:dict):
        pass


class state_diff:
    def __init__(self,id,diff_list):
        self.id:int = id
        self.diff_list:list[Nucleotide_node] = diff_list


class Strand_graph():
    def __init__(self,states = None):
        self._nodes: dict[int, Nucleotide_node] = {}
        self._current_max_node_index = 0
        self.states = states
        self._roots = []
        self._tails = []

    @property
    def tails(self) -> tuple[int]:
        return tuple(self._tails)
    @property
    def roots(self) -> tuple[int]:
        return tuple(self._roots)
    @property
    def node(self) -> MappingProxyType:
        return MappingProxyType(self._nodes)
    
    def get_node(self,id:int) -> Nucleotide_node:
        return self._nodes[id]
                
    def load_node(self,node):
        self._nodes[node.id] = node

    def add_node(self,node):
        assert node.id > self._current_max_node_index 
        self._nodes[node.id] = node
        self._roots.append(node.id)
        self._tails.append(node.id)
        self._current_max_node_index = node.id
    def remove_node(self,id):
        self._nodes.pop(id)
        if id in self._roots:
            self._roots.remove(id)
        if id in self._tails:
            self._tails.remove(id)

    def to_dict(self):
        output= []
        for root in self._roots:
            node =  self._nodes[root]
            while node.next_id is not None:
                output.append(node.to_dict())
                node = self._nodes[node.next_id]
            output.append(node.to_dict())
                

        return output

    def join_chains(self,a:int,b:int)->None:
        assert a in self._tails
        assert b in self._roots

        self._tails.pop(self._tails.index(a))
        self._roots.pop(self._roots.index(b))

        self._nodes[a].add_interaction("3p",interaction("3p","5p",b))
        self._nodes[b].add_interaction("5p",interaction("5p","3p",a))

    def split_chain(self,a:int):
        assert a not in self._tails
        next =  self._nodes[a].next_id
        self._tails.append(a)
        self._roots.append(next)
        print(self._nodes[a]._connections)
        self._nodes[a]._connections["3p"] = None
        self._nodes[next]._connections["5p"] = None
    
    def find_tails(self):
        for root in self._roots:
            node = self._nodes[root]
            while node._connections["3p"] is not None:
                node =  self._nodes[node._connections["3p"].target]
            self._tails.append(node._id)
    
    def states_to_dict():
        pass

    def add_diff(self,diff:state_diff):
        pass

    def remove_diff(self,index):
        pass


class motif_graph:
    def __init__(self):
        super().__init__()
    
    

class RGF:
    def __init__(self,file=None):
        self.file = None
        self.meta_data = {}
        self.design = {}
        self.derived = {}
        self.attached = {}
        self.current_max_motif_index = 0
        self.strand_graph = Strand_graph()
        self.motif_graph = motif_graph()
    
    @classmethod
    def load(self,file):
        rgf = RGF()
        with open(file) as f:
            data = json.load(f)
        validate(data,schema)
        rgf.file = file
        rgf.meta_data = data["Metadata"]
        rgf.design = data["Design"]
        rgf.derived = data.get("Derived Data")
        rgf.attached = data.get("attached data")

        rgf.strand_graph._current_max_node_index = int(rgf.meta_data.get("CurrentMaxNodeIndex"))
        rgf.current_max_motif_index= int(rgf.meta_data.get("CurrentMaxMotifIndex"))
        rgf.strand_graph._roots = list(rgf.design.get("Chains"))
        for i in rgf.design["Strand Graph"]:
            rgf.strand_graph.load_node(Nucleotide_node.dict_to_node(i))
        for i in rgf.design.get("Motif Graph",[]):
            rgf.strand_graph.load_node(motif.dict_to_node(i))
        rgf.strand_graph.find_tails()
        return rgf
    
    def to_dict(self):
        self_dict = {
            "Metadata":self.meta_data,
            "Design":self.design
        }
        self.design["Chains"] = self.strand_graph._roots
        self.design["Strand Graph"] = self.strand_graph.to_dict()

        if self.derived is not None:
            self_dict["Derived data"] = self.derived
        if self.attached is not None:
            self_dict["attached data"] = self.attached

        return self_dict


    def save_to_json(self,file_name = None):
        if file_name is None:
            file_name = self.file
        data = self.to_dict()
        self.meta_data["CurrentMaxNodeIndex"] = self.strand_graph._current_max_node_index
        self.meta_data["CurrentMaxMotifIndex"] = self.current_max_motif_index
        validate(data,schema)
        with open(file_name, "w") as f:
            json.dump(data,f,indent=2)

    def get_strand_roots(self)->list[int]:
        return self.strand_graph._roots
        
    def join_chains(self,a:int,b:int):
        self.strand_graph.join_chains(a,b)
    def split_chain(self,a):
        self.strand_graph.split_chain(a)

    def add_graph(self,other:RGF):
        pass
