namespace MGroup.LinearAlgebra.Serialization
{
	using System.IO;
	using System.Linq;
	using System.Reflection;
	using System.Runtime.CompilerServices;
	using System.Runtime.Serialization;

	public static class BinaryObjectSerializer
	{
		public static void Serialize(Stream stream, object graph)
		{
			if (stream == null) throw new ArgumentNullException(nameof(stream));
			if (graph == null) throw new ArgumentNullException(nameof(graph));

			using (var writer = new BinaryWriter(stream, System.Text.Encoding.UTF8, true))
			{
				WriteValue(writer, graph);
			}
		}

		public static object Deserialize(Stream stream)
		{
			if (stream == null) throw new ArgumentNullException(nameof(stream));

			using (var reader = new BinaryReader(stream, System.Text.Encoding.UTF8, true))
			{
				return ReadValue(reader);
			}
		}

		private static void WriteValue(BinaryWriter writer, object value)
		{
			writer.Write(value != null);
			if (value == null) return;

			Type type = value.GetType();
			writer.Write(type.AssemblyQualifiedName);

			if (type.IsEnum)
			{
				WriteValue(writer, Convert.ChangeType(
					value, Enum.GetUnderlyingType(type)));
			}
			else if (IsPrimitive(type))
			{
				WritePrimitive(writer, value, type);
			}
			else if (type.IsArray)
			{
				Array array = (Array)value;

				writer.Write(array.Rank);

				for (int i = 0; i < array.Rank; ++i)
				{
					writer.Write(array.GetLength(i));
				}

				foreach (object item in array)
				{
					WriteValue(writer, item);
				}
			}
			else
			{
				FieldInfo[] fields = GetFields(type);

				writer.Write(fields.Length);

				foreach (FieldInfo field in fields)
				{
					writer.Write(field.DeclaringType.AssemblyQualifiedName);
					writer.Write(field.Name);
					WriteValue(writer, field.GetValue(value));
				}
			}
		}

		private static object ReadValue(BinaryReader reader)
		{
			if (!reader.ReadBoolean()) return null;

			string typeName = reader.ReadString();
			Type type = Type.GetType(typeName, throwOnError: true);

			if (type.IsEnum)
			{
				object underlying = ReadValue(reader);
				return Enum.ToObject(type, underlying);
			}

			if (IsPrimitive(type))
			{
				return ReadPrimitive(reader, type);
			}

			if (type.IsArray)
			{
				int rank = reader.ReadInt32();
				int[] lengths = new int[rank];

				for (int i = 0; i < rank; ++i)
				{
					lengths[i] = reader.ReadInt32();
				}

				Type elementType = type.GetElementType();
				Array array = Array.CreateInstance(elementType, lengths);

				int[] indices = new int[rank];

				ReadArrayElements(reader, array, indices, 0);

				return array;
			}

			if (!type.IsSerializable)
			{
				throw new SerializationException($"Type {type.FullName} is not marked Serializable.");
			}

			object instance = RuntimeHelpers.GetUninitializedObject(type);

			int fieldCount = reader.ReadInt32();

			for (int i = 0; i < fieldCount; ++i)
			{
				string declaringTypeName = reader.ReadString();
				string fieldName = reader.ReadString();

				Type declaringType = Type.GetType(declaringTypeName, throwOnError: true);

				FieldInfo field = declaringType.GetField(
					fieldName,
					BindingFlags.Instance |
					BindingFlags.Public |
					BindingFlags.NonPublic |
					BindingFlags.DeclaredOnly);

				if (field == null)
				{
					throw new SerializationException(
						$"Field {declaringType.FullName}.{fieldName} not found.");
				}

				object fieldValue = ReadValue(reader);
				field.SetValue(instance, fieldValue);
			}

			return instance;
		}

		private static void ReadArrayElements(BinaryReader reader, Array array, int[] indices, int dimension)
		{
			for (int i = 0; i < array.GetLength(dimension); ++i)
			{
				indices[dimension] = i;

				if (dimension == array.Rank - 1)
				{
					array.SetValue(ReadValue(reader), indices);
				}
				else
				{
					ReadArrayElements(reader, array, indices, dimension + 1);
				}
			}
		}

		private static FieldInfo[] GetFields(Type type)
		{
			var fields = new System.Collections.Generic.List<FieldInfo>();

			for (Type current = type;
				 current != null && current != typeof(object);
				 current = current.BaseType)
			{
				fields.AddRange(current.GetFields(
						BindingFlags.Instance |
						BindingFlags.Public |
						BindingFlags.NonPublic |
						BindingFlags.DeclaredOnly)
					.Where(f => !f.IsNotSerialized));
			}

			return fields.ToArray();
		}

		private static bool IsPrimitive(Type type)
		{
			return type.IsPrimitive ||
				   type == typeof(string) ||
				   type == typeof(decimal) ||
				   type == typeof(DateTime) ||
				   type == typeof(Guid) ||
				   type == typeof(TimeSpan);
		}

		private static void WritePrimitive(
			BinaryWriter writer, object value, Type type)
		{
			if (type == typeof(string)) writer.Write((string)value);
			else if (type == typeof(bool)) writer.Write((bool)value);
			else if (type == typeof(byte)) writer.Write((byte)value);
			else if (type == typeof(sbyte)) writer.Write((sbyte)value);
			else if (type == typeof(short)) writer.Write((short)value);
			else if (type == typeof(ushort)) writer.Write((ushort)value);
			else if (type == typeof(int)) writer.Write((int)value);
			else if (type == typeof(uint)) writer.Write((uint)value);
			else if (type == typeof(long)) writer.Write((long)value);
			else if (type == typeof(ulong)) writer.Write((ulong)value);
			else if (type == typeof(float)) writer.Write((float)value);
			else if (type == typeof(double)) writer.Write((double)value);
			else if (type == typeof(char)) writer.Write((char)value);
			else if (type == typeof(decimal))
			{
				foreach (int part in decimal.GetBits((decimal)value))
				{
					writer.Write(part);
				}
			}
			else if (type == typeof(DateTime)) writer.Write(((DateTime)value).ToBinary());
			else if (type == typeof(Guid)) writer.Write(((Guid)value).ToByteArray());
			else if (type == typeof(TimeSpan)) writer.Write(((TimeSpan)value).Ticks);
			else throw new NotSupportedException($"Unsupported primitive type: {type.FullName}");
		}

		private static object ReadPrimitive(BinaryReader reader, Type type)
		{
			if (type == typeof(string)) return reader.ReadString();
			if (type == typeof(bool)) return reader.ReadBoolean();
			if (type == typeof(byte)) return reader.ReadByte();
			if (type == typeof(sbyte)) return reader.ReadSByte();
			if (type == typeof(short)) return reader.ReadInt16();
			if (type == typeof(ushort)) return reader.ReadUInt16();
			if (type == typeof(int)) return reader.ReadInt32();
			if (type == typeof(uint)) return reader.ReadUInt32();
			if (type == typeof(long)) return reader.ReadInt64();
			if (type == typeof(ulong)) return reader.ReadUInt64();
			if (type == typeof(float)) return reader.ReadSingle();
			if (type == typeof(double)) return reader.ReadDouble();
			if (type == typeof(char)) return reader.ReadChar();

			if (type == typeof(decimal))
			{
				return new decimal(new[]
				{
				reader.ReadInt32(),
				reader.ReadInt32(),
				reader.ReadInt32(),
				reader.ReadInt32()
			});
			}

			if (type == typeof(DateTime)) return DateTime.FromBinary(reader.ReadInt64());

			if (type == typeof(Guid)) return new Guid(reader.ReadBytes(16));

			if (type == typeof(TimeSpan)) return TimeSpan.FromTicks(reader.ReadInt64());

			throw new NotSupportedException($"Unsupported primitive type: {type.FullName}");
		}
	}
}
