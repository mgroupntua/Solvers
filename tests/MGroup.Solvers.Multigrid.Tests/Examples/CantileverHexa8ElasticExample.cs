namespace MGroup.Solvers.Multigrid.Tests.Examples
{
	using System;
	using System.Collections.Generic;
	using System.Linq;
	using System.Reflection;
	using System.Text;
	using System.Threading.Tasks;

	using MGroup.Constitutive.Structural;
	using MGroup.Constitutive.Structural.BoundaryConditions;
	using MGroup.Constitutive.Structural.Continuum;
	using MGroup.Constitutive.Structural.Planar;
	using MGroup.Constitutive.Structural.Transient;
	using MGroup.FEM.Structural.Continuum;
	using MGroup.MSolve.Discretization;
	using MGroup.MSolve.Discretization.Entities;
	using MGroup.MSolve.Discretization.Meshes.Generation.Custom;
	using MGroup.MSolve.Discretization.Meshes.Structured;
	using MGroup.Solvers.Multigrid.Geometric.Grids;

	public class CantileverHexa8ElasticExample
	{
		public double LengthX { get; set; } = 3.0;

		public double LengthY { get; set; } = 1.0;

		public double LengthZ { get; set; } = 2.0;

		public double YoungModulus { get; set; } = 9.0e5;

		public double PoissonRatio { get; set; } = 0.3;

		public double[] EndPointLoads { get; set; } = [0, 4000, 3000];

		public int SupportedAxis { get; set; } = 0;

		public Model CreateFemModel(UniformGrid3D grid)
		{
			const int subdomainID = 0;

			// Material and section properties
			var material = new ElasticMaterial3D(YoungModulus, PoissonRatio);
			var dynamicProperties = new TransientAnalysisProperties(1.0, 0.0, 0.0);

			// Model with 1 subdomain
			var model = new Model();
			model.SubdomainsDictionary.Add(subdomainID, new Subdomain(subdomainID));

			// Generate mesh
			UniformCartesianMesh3D mesh = grid.CreateMesh([0, 0, 0], [LengthX, LengthY, LengthZ]);

			// Add nodes to the model
			foreach ((int nodeID, double[] coords) in mesh.EnumerateNodes())
			{
				model.NodesDictionary[nodeID] = new Node(nodeID, coords[0], coords[1], coords[2]);
			}

			// Add Quad4 elements to the model
			var factory = new ContinuumElement3DFactory(material, dynamicProperties);
			foreach ((int elementID, int[] nodeIDs) in mesh.EnumerateElements())
			{
				// Gather nodes
				int numNodes = nodeIDs.Length;
				var elementNodes = new INode[numNodes];
				for (int n = 0; n < numNodes; n++)
				{
					elementNodes[n] = model.NodesDictionary[nodeIDs[n]];
				}

				elementNodes = ConvertToBatheOrder(elementNodes);

				CellType cellType = mesh.CellType;
				ContinuumElement3D element = factory.CreateElement(cellType, elementNodes);
				element.ID = elementID;
				model.ElementsDictionary.Add(elementID, element);
				model.SubdomainsDictionary[subdomainID].Elements.Add(element);
			}

			// Clamp boundary condition at one end
			(IEnumerable<INode> supportedNodes, INode[] loadedNodes) = FindBoundaryNodes(model);
			var dirichletBCs = new List<INodalDisplacementBoundaryCondition>();
			foreach (var node in supportedNodes)
			{
				dirichletBCs.Add(new NodalDisplacement(node, StructuralDof.TranslationX, 0));
				dirichletBCs.Add(new NodalDisplacement(node, StructuralDof.TranslationY, 0));
				dirichletBCs.Add(new NodalDisplacement(node, StructuralDof.TranslationZ, 0));
			}

			// Apply concentrated load at the other end
			var neumannBCs = new List<INodalLoadBoundaryCondition>();
			StructuralDof[] loadedDofs = [StructuralDof.TranslationX, StructuralDof.TranslationY, StructuralDof.TranslationZ];
			foreach (var node in loadedNodes)
			{
				for (int d = 0; d < 3;  d++)
				{
					if (EndPointLoads[d] != 0.0)
					{
						neumannBCs.Add(new NodalLoad(node, loadedDofs[d], EndPointLoads[d] / loadedNodes.Length));
					}
				}
			}

			model.BoundaryConditions.Add(new StructuralBoundaryConditionSet(dirichletBCs, neumannBCs));

			return model;
		}

		private (IEnumerable<INode> supportedNodes, INode[] loadedNodes) FindBoundaryNodes(Model model)
		{
			var tol = 1E-10; //TODO: this should be chosen w.r.t. the element size along X
			IEnumerable<INode> supportedNodes;
			INode[] loadedNodes;
			if (SupportedAxis == 0)
			{
				supportedNodes = model.NodesDictionary.Values.Where(node => Math.Abs(node.X) <= tol);
				loadedNodes = model.NodesDictionary.Values.Where(node => Math.Abs(node.X - LengthX) <= tol).ToArray();
			}
			else if (SupportedAxis == 1)
			{
				supportedNodes = model.NodesDictionary.Values.Where(node => Math.Abs(node.Y) <= tol);
				loadedNodes = model.NodesDictionary.Values.Where(node => Math.Abs(node.Y - LengthY) <= tol).ToArray();
			}
			else if (SupportedAxis == 2)
			{
				supportedNodes = model.NodesDictionary.Values.Where(node => Math.Abs(node.Z) <= tol);
				loadedNodes = model.NodesDictionary.Values.Where(node => Math.Abs(node.Z - LengthZ) <= tol).ToArray();
			}
			else
			{
				throw new ArgumentException("The loaded axis must be 0 (x), 1 (y) or 2 (z)");
			}

			return (supportedNodes, loadedNodes);
		}

		private INode[] ConvertToBatheOrder(INode[] standardNodes)
		{
			if (standardNodes == null) throw new ArgumentNullException(nameof(standardNodes));

			if (standardNodes.Length != 8) throw new ArgumentException(
					"A Hexa8 element must have exactly 8 nodes.",
					nameof(standardNodes));

			int[] permutation = { 6, 7, 4, 5, 2, 3, 0, 1 };

			return permutation
				.Select(i => standardNodes[i])
				.ToArray();
		}
	}
}
